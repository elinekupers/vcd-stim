function [mot_fields, dotlocs, rng_seed] = vcd_hMT_loc(params, varargin)
% VCD stimulus creation function for augmented fLOC localizer stimuli.
% 
% This function will create contracting, expanding or stationary moving-dot 
% fields from scratch, with the purpose of localizing human MT+ (hMT+)
% complex.
%
% DOT MOTION STIMULUS PARAMETERS:
% * Moving dots traveled toward fixation (contracting), away from fixation (expanding) or no motion.
% * single dot speed                   : (8°/sec)
% * expanding-contracting motion cycle : 1 Hz
% * Aperture size                      : 12° diameter circular aperture = close to height of BOLDscreen (12.2 deg) at CMRR
% * Movie duration                     : 4 s (240 frames; assuming 60 Hz rate);
% * Dot color                          : 50/50 white/black dots on a mean luminance square gray background
% * Dot diameter                       : 0.068°
% * Dot motion coherence               : 100% (all dots move eccentric in either inward, outward or stationary position)
% * Dot lifetime                       : 0.1 s (6 frames; assuming 60 Hz rate)
% * Dot update rate                    : 1 (every 16.7 ms frame)
%
% INPUTS:
% params                : vcd parameter struct, requires "stim" and "disp" field
%   params.stim         : vcd stimulus parameters, output of vcd_getStimParams
%   params.disp         : vcd display parametres, output of vcd_getDisplayParams
% [nr_iterations]       : (int) nr of unique contracting, expanding and static movies.  default = 1.
% [pixoffset]           : (double) [x,y] offset of center in pixels.  default = no offset: [0 0] 
% [store_images]          : (logical) store created dot motion movie as mp4.  default = false.
% [save_dir]            : (char string) folder path where stimulus movie is stored as mp4.  default = ./figs/[params.disp.name]/localizer/afloc'
%
% OUTPUTS:
% mot_fields            : (cell) 3 x nr_iterations. dot motion fields for contracting dot motion, expanding dot motion, or no motion (fixed position) 
% dotlocs               : (cell) 3 x nr_iterations. Each cell contains a 2 x n dots x n frames array, with the individual dot locations on the screen (in pixels) relative to the center [0 0] 
% rng_seed              : (matrix) 3 x nr_iterations. random number generator seed for each dot motion movie.
%
%
% Example:
% params.stim = vcd_getStimParams('disp_name','7TAS_BOLDSCREEN32');
% params.disp = vcd_getDisplayParams('7TAS_BOLDSCREEN32');
% [mot_fields, dotlocs, rng_seed] = vcd_hMT_loc(params)

%% Parse inputs
p = inputParser;
p.addRequired('params'          , @isstruct);                                  % params struct
p.addParameter('nr_iterations'  , 1       , @isint);                           % number of unique movies desired.  default: 1.
p.addParameter('pixoffset'      , [0 0]   , @(x) isnumeric(x) & ismatrix(x));          % [x,y] offset of center in pixels  default = no offset: [0 0] 
p.addParameter('store_images'     , false, @islogical);                          % store created images as png or hMT movie as mp4.
p.addParameter('save_dir'       , fullfile(vcd_rootPath,'figs',params.disp.name,'localizer','afloc','hmt'), @ischar);
p.addParameter('verbose'        , true, @islogical);


% Parse inputs
p.parse(params, varargin{:});

% Rename variables into general params struct
rename_me = fieldnames(p.Results);
for ff = 1:length(rename_me)
    eval([sprintf('%s = p.Results.%s;', rename_me{ff},rename_me{ff})]);
end
clear rename_me ff p

if ~isfield(params,'verbose') || isempty(params.verbose)
    params.verbose = false;
end

% SPATIAL PARAMETERS
ap_diam_deg   = floor(params.disp.h_deg); % 12 deg visual angle
ap_diam_pix   = round((ap_diam_deg*params.disp.ppd)/2)*2;
dot_diam_pix  = 2*params.stim.rdk.dots_size_pix; % 6 pixels (0.068 deg) // x2 diameter of RDK stim (0.25 deg was used for Huk et al. 2002 J Neurosci)
rect_box_sz   = params.disp.h_pix; % height of the display (1080 pixels for BOLDscreen)

% Define an circular aperture in screen
stim_center = pixoffset; % [x y] in pixels. center point will be center of screen by default

% Define smaller dot aperture in pixels. (=actual stimulus)
% NOTE ap_radius is the 6-degree radius (in pixels) for the particular display,
% minus the size of a pixel radius from horizontal and vertical sides.
% * BOLDscreen:   2116/2 = 1058 --> 1058 - 6 pixels from each side = total diameter of 1046 pixels
stim_radius = [ap_diam_pix ap_diam_pix]./2 - dot_diam_pix;     % [w h] in pixels

% Define larger dot aperture in pixels. (=support stimulus)
% We then define a larger circular aperture where we draw individual dots
% where the diameter of the large circle is 3 x Full movement length
% (i.e., nr of pixels traveled by params.stim.rdk.dots_speed) so we have
% plenty of padding. We then mask this larger dot frame with a smaller
% circle (radius of 6 deg - radius of one dot to avoid dots being placed
% outside the smaller circular aperture).
% Dots that are outside the smaller aperture will be discarded.
% This means a particular dot can initially exist OUTSIDE the 12-diameter
% stimulus aperture (and thus will be ignored) and travel into the aperture
% during their lifetime (and thus will be present in the movie).
% Similarly, a particular dot can initially exist INSIDE the 12-diameter
% stimulus aperture (present) and travel outside the aperture during their
% lifetime (ignored).
support_radius_pix = [ap_diam_pix ap_diam_pix]./2;        % [w h] in pixels

% how many dots do we need to preserve the overall density.
support_area_deg2 = (pi*((rect_box_sz/params.disp.ppd).^2));            % 447.04 deg^2 for BOLD screen
dot_area_deg2     = (pi*(((0.5*dot_diam_pix)/params.disp.ppd).^2));     % 0.0036 deg^2 for BOLD screen

% We calculate the density of dots within the stimulus aperture.
% We ensure a round number such that we have an equal nr of white and blank
% dots. To get dot density, aim for same as 2% in Toottel et al. 1995
% (https://doi.org/10.1523/JNEUROSCI.15-04-03215.1995). It reads like Huk
% et al. 2002 JNeuro also used this density percentage.
ndot_density  = 0.0025; % percentages of total area within circular aperture (dots/deg^2) // for reference: RDK stim density = 15.9 dots / deg^2;
ndots_support = round(((ndot_density * support_area_deg2)/dot_area_deg2) /2)*2; % XX dots for BOLDscreen

% Define number of frames within a single RDK video
dur_sec      = 4;
dur_frames   = dur_sec*params.stim.presentationrate_hz;             % duration of individual dot movie in nr of presentation frames (each frame = 16.67 ms)
dot_interval = params.stim.rdk.dots_interval;
num_frames   = dur_frames/dot_interval;

% Define speed of contraction/expansion
speed_deg_s     = 16; %8; % speed in deg per frame (currently set to 8 deg/s).  Same as rdk dots_speed (and Huk et al. 2002 MT loc)
speed_pix_frame = (speed_deg_s*params.disp.ppd)/params.stim.presentationrate_hz; % speed in pixels per frame
moddir_inout_hz = 1; % cycle of in-ward vs outward [-1:1] dot motion
dot_interval    = 1;                                            % update dots every frame (60 Hz) (not used for now)
dot_lifetime    = 0.1 * params.stim.presentationrate_hz;        % in frames (set to 6 frames or 0.1 seconds)

% Create anon motion direction sine wave function
mot_dir_sine = @(ph,dur_sec,num_frames) sin(ph*pi + linspace(-1*pi*dur_sec, pi*dur_sec,num_frames));
mot_dir_ph   = [0, 0.5, 1, 1.5]; % fractions of pi to implement shift phase of motion direction sine wave
dot_dir_name = {'inoutward','stationary'};

%% Preallocate space
% A cell array for each unique rdk video:
% 3 directions (in vs out vs stationary)
mot_fields     = cell(length(dot_dir_name), length(mot_dir_ph), nr_iterations);
dotlocs        = mot_fields;

%% RNG seed parameters
rseed    = [1000 2010];
num_col  = size(params.stim.rdk.dots_color,1);
rng_seed = NaN(length(dot_dir_name), length(mot_dir_ph), nr_iterations);

% store fixed localizer parameters
loc_params = struct();
loc_params.spatial = [];
loc_params.spatial.ap_diam_deg = ap_diam_deg;
loc_params.spatial.ap_diam_pix = ap_diam_pix; 
loc_params.spatial.dot_diam_pix = dot_diam_pix;
loc_params.spatial.rect_box_sz = rect_box_sz;
loc_params.spatial.stim_center = stim_center;
loc_params.spatial.stim_radius = stim_radius;
loc_params.spatial.support_radius_pix = support_radius_pix;
loc_params.spatial.support_area_deg2 = support_area_deg2;
loc_params.spatial.dot_area_deg2 = dot_area_deg2;
loc_params.spatial.ndot_density = ndot_density;
loc_params.spatial.ndots_support = ndots_support;
loc_params.spatial.global_rseed = rseed;
loc_params.temporal.dur_sec = dur_sec;
loc_params.temporal.dur_frames = dur_frames;
loc_params.temporal.dot_interval = dot_interval;
loc_params.temporal.num_frames = num_frames;
loc_params.temporal.speed_deg_s = speed_deg_s;
loc_params.temporal.speed_pix_frame = speed_pix_frame;
loc_params.temporal.moddir_inout_hz = moddir_inout_hz;
loc_params.temporal.dot_interval = dot_interval;
loc_params.temporal.dot_lifetime = dot_lifetime;
loc_params.temporal.mot_dir_sine = mot_dir_sine;
loc_params.temporal.mot_dir_ph = mot_dir_ph;
loc_params.temporal.dot_dir_name = dot_dir_name;

%% Folder to store RDK videos
saveStimDir = fullfile(vcd_rootPath, 'workspaces','stimuli',params.disp.name,'localizer',['hMT_' datestr(now,'yyyymmdd')]);
if ~exist(saveStimDir,'dir'), mkdir(saveStimDir); end
saveFigsDir = fullfile(vcd_rootPath, 'figs', params.disp.name, 'localizer',['hMT_' datestr(now,'yyyymmdd')]);
if ~exist(fullfile(saveFigsDir),'dir'), mkdir(fullfile(saveFigsDir)); end

%% Create localizer images
fH = figure(1); clf;
set(gcf,'Position',[0 0 rect_box_sz, rect_box_sz], ...
    'Units','Pixels','Renderer','OpenGL','PaperUnits','normalized')

for iter = 1:nr_iterations
    
    for bb = 1:length(dot_dir_name)

        for pp = 1:length(mot_dir_ph)
            % Tell user what motion direction this is
            if verbose
                fprintf('\n[%s]: Motion direction: %s', mfilename, dot_dir_name{bb});
            end

            % Get motion direction in degrees
            if strcmp(dot_dir_name{bb}, 'stationary')
                curr_motdir = zeros(1,length(num_frames));
            elseif strcmp(dot_dir_name{bb}, 'inoutward')
                % Given that the motion direction is 1 Hz sinusoidal, and we have 3.5 seconds stim durations.
                % We shift the phase by 1/4 pi for every iteration, to avoid sampling more
                % inward than outward motion directions.
                mot_ph      = mot_dir_ph(pp); % motion direction since phase [0, 0.5, 1, 1.5]
                curr_motdir = mot_dir_sine(mot_ph, dur_sec, num_frames); % create sinusoidal RDK inward/outward motion, where -1 = inward, +1 = outward, 0 = stationary
            else
                error('wtf')
            end
            
            % Initialize and reset rng for each RDK video (will apply to
            % rand, randn, and randi)
            RandStream.setGlobalStream(RandStream('mt19937ar','seed',prod(rseed)));
            clock_seed = sum(100*clock);
            RandStream.setGlobalStream(RandStream('mt19937ar','seed',clock_seed));
            rng_seed(bb, pp, iter) = clock_seed;
            
            %% CREATE DOT MOVIE FRAMES
            
            % Allocate space for new dots for the entire support,
            % as well as their kill time and position in this rdk movie
            all_dots            = NaN(ndots_support,2);
            all_dots_kill_time  = NaN(ndots_support,1);
            stored_dot_pos  = NaN(ndots_support,2,num_frames); % only the ones that are in the stimulus aperture
            
            % Select color (50:50 black:white)
            colori = ([0 randperm(ndots_support-1)]) < ceil(ndots_support/num_col);
            col    = params.stim.rdk.dots_color(colori+1,:);
            assert(isequal(sum(colori==0),sum(colori==1)));
            
            % Create fresh batch of dots in larger circle
            for ii = 1:ndots_support
                
                enoughSpace = 0;
                while ~enoughSpace
                    
                    % initialize dot spatial positions by assigning random
                    % [r,theta] for [eccen,angle] coordinates for the entire
                    % support frame (later we will trim this)
                    r          = sqrt(rand)*support_radius_pix(1); % eccentricity in pix relative to aperture center [0,0]
                    theta      = (2*pi)*rand(); % angle in radians
                    
                    all_dots(ii,1) = (r.*cos(theta)); % cartesian coords (in pix)
                    all_dots(ii,2) = (r.*sin(theta)); % cartesian coords (in pix)
                    
                    % check spacing relative to the other dots
                    dotdist = sqrt((all_dots(~isnan(all_dots(~isnan(all_dots(:,1)),1)),1) - all_dots(ii,1)).^2 + ...
                        (all_dots(~isnan(all_dots(:,2)),2) - all_dots(ii,2)).^2);
                    dotdist(ii) = 0; % distance of dot to itself is 0
                    
                    % check distance to center
                    r0 = sqrt(all_dots(ii,1).^2 + all_dots(ii,2).^2);
                    
                    % If dots do not overlap and are not in the center, then we
                    % continue
                    if (min(dotdist(:)) >= 0) && (r0 > 0)
                        enoughSpace = 1;
                    end
                end
                
                % Initialize dot kill time for all dots (starting from frame 1)
                if strcmp(dot_dir_name{bb},'stationary') % for stationary dots, we only need one frame
                    num_frames = 1;
                    all_dots_kill_time(ii) = num_frames+1;
                else
                    all_dots_kill_time(ii) = 1 + rand().*dot_lifetime;
                end
            end
            
            
            % Reset video frames
            frames = [];
            
            % loop over time frames
            for curr_frame = 1:num_frames
                
                % Check whether the dot has reached its 'kill time'
                % based on frames.  If it's time to die
                % get a new random position.
                % Even if center is outside the stimulus circle
                % it will still "live" off screen in case it may
                % move inside the circle later..
                for ii = 1:ndots_support
                    
                    % convert to polar coords
                    [pa, ecc] = cart2pol(all_dots(ii,1),all_dots(ii,2)); % [x,y] in pix to polar angle (radians) and eccentricity in pixels
                    
                    % Update eccentricity: If curr_motdir = -1 = contraction, +1 = expansion, 0 = stationary
                    new_r = ecc + curr_motdir(curr_frame)*speed_pix_frame;
                    
                    % If dot is at center, generate new dot location (leave dot kill time as is?)
                    % If dot moves outside the aperture, we don't care? (or deal
                    % with it later?)
                    if (new_r <= 0)
                        new_r = sqrt(rand)*support_radius_pix(1);
                    end
                    
                    % convert dot locs back to cartesian
                    [x,y] = pol2cart(pa, new_r); % convert polar angle in rad and ecc in pix and updated eccentricity to [x,y] in pix
                    all_dots(ii,:) = [x,y]; %
                    
                    if curr_frame > all_dots_kill_time(ii)
                        
                        % if so, we create dot with a new kill time and a
                        % new random x and y coordinate
                        enoughSpace = 0;
                        while ~enoughSpace
                            
                            % Update dot spatial positions by assigning new
                            % random [angle,eccen] coordinate
                            % (anywhere in the large circle). keep the same color
                            r     = sqrt(rand)*support_radius_pix(1);
                            theta = (2*pi)*rand();
                            
                            % cartesian coords (in deg vis angle)
                            all_dots(ii,1) = (r.*cos(theta));
                            all_dots(ii,2) = (r.*sin(theta));
                            
                            % check spacing relative to the other dots
                            dotdist = sqrt((all_dots(~isnan(all_dots(:,1)),1) - all_dots(ii,1)).^2 + ...
                                (all_dots(~isnan(all_dots(:,2)),2) - all_dots(ii,2)).^2);
                            dotdist(ii) = 0; % distance of dot to itself is 0
                            
                            if (min(dotdist(:)) >= 0)
                                enoughSpace = 1;
                            end
                        end
                        
                        % update dot_kill_time
                        all_dots_kill_time(ii) = curr_frame + dot_lifetime -1;
                    end
                end
                
                
                % check which dots are inside the stimulus circle
                inside = isInsideAperture(all_dots, stim_center, stim_radius);
                
                % Now grab stim dots (if dots aren't inside stim
                % circle, then don't bother drawing)
                stim_dots = all_dots(inside,:);
                stim_col  = col(inside,:);
                
                
                % Create frame with gray background
                figure(fH);
                clf; hold all;
                ax = gca;
                ax.Units = 'pixels';
                
                % Draw gray background as a square patch
                rct = rectangle('Position',[stim_center(1)-(rect_box_sz/2),stim_center(2)-(rect_box_sz/2), ...
                    rect_box_sz,rect_box_sz],'FaceColor',[ones(1,3).*params.stim.bckgrnd_grayval]./255, 'EdgeColor', 'none');
                
                for mm = 1:size(stim_dots,1)
                    set(drawellipse(stim_dots(mm,1),stim_dots(mm,2),0, ...
                        dot_diam_pix,dot_diam_pix, ...
                        [],[],{stim_col(mm,:)./255},180),'EdgeColor','none');
                end
                
                colormap gray; axis off square tight;
                set(gca, 'CLim',[0 1]);
                
                % Store location of each individual dot in case we want to check it later
                stored_dot_pos(inside,:,curr_frame) = all_dots(inside,:);
                
                % % debug visualization thing
                %         scatter(0,0,'rx');
                
                % set axis position
                axis off
                set(gca,'Units','normalized', 'Position',[0 0 1 1]);
                set(gcf,'InvertHardCopy', 'off');
                
                % set figure window position
                %             set(gcf,'Position',[0 0 884 884]) %setfigurepos([0 0 rect_box_sz rect_box_sz])
                set(gcf,'Position',[0 0 791 791])
                % write to temp.png
                screenppd = get(0,'ScreenPixelsPerInch');
                files = printnice(fH,[1 88],'~/Desktop/temp');
                
                % read it in
                im0 = imread(files{1});
                
                % Crop
                assert(isequal(size(im0,1),size(im0,2)))
                if size(im0,1)~=1080
                    im = imresize(im0,rect_box_sz/size(im0,1));
                else
                    im = im0;
                end
                assert(isequal(size(im),[rect_box_sz rect_box_sz 3]))
                clear im0
                
                % store frame
                frames = cat(4,frames,im);
                
                % clean up
                clear f im
                
            end % frame loop
            
            % Store rdk video and dot positions in cell array
            mot_fields{bb,pp,iter} = frames;
            dotlocs{bb,pp,iter}    = stored_dot_pos;
            
            if store_images
                % save intermediate stage in case matlab crashes
                rdk_rng_seed = clock_seed;
                save(fullfile(saveStimDir, sprintf('%03d_vcd_hMT_%s_ph%s.mat', iter, dot_dir_name{bb}, strrep(num2str(mot_ph),'.','pt'))),'frames','rdk_rng_seed','stored_dot_pos','-v7.3');
                
                %             % Create RDK movie (mp4, with compression)
                %             if strcmp(dot_dir_name{bb},'stationary')
                %                 frames_to_plot = repmat(frames,[1 1 1 dur_frames]);
                %                 fname_vid = sprintf('%03d_vcd_hMT_%s_phNaN',iter, dot_dir_name{bb});
                %             else
                %                 frames_to_plot = frames;
                %                 fname_vid = sprintf('%03d_vcd_hMT_%s_ph%s',iter, dot_dir_name{bb}, strrep(num2str(0.5),'.','pt'));
                %             end
                %                 vcd_createStimVideo(frames_to_plot, 1/params.stim.presentationrate_hz, ...
                %                     saveFigsDir,fname_vid, []);
                %             close(101)
                %             clear frames_to_plot
            end
            
            clear frames
        end % phase of sinusoidal motion direction
    end % static vs motion 
end % motion direction


if store_images
    % save iteration set
    save(fullfile(saveStimDir, sprintf('vcd_hMT_%s.mat', datestr(now,30))),'params','loc_params', 'mot_fields','dotlocs','rng_seed','-v7.3');
end


return