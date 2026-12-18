function [floc_im, zebra_im, hmt_im] = vcd_create_afloc_stim(params, varargin)
% VCD function to create the localizer stimuli for VCD stimulus position.
%
%   afloc_stim = vcd_create_afloc_stim(params, varargin)
% 
% INPUTS
% 
%
% OUTPUTS
%   afloc_stim  
%
% 
% What we want: All images for one GIANT augmented functional localizer,
% where all (30?) conditions will be coded in one big condition table.
% 7 A - 
%
%
% ---- Stim type 1: Updated/adapted fLoc (w/ food items) + lame slow fixation task
% * FoV: 8.4 x 8.4° for the majority, except for the left, right and single dot ring
% * Presentation rate: 2 images per second (2 Hz)
% * Presentation cycle: 4-s mini block (8 frames). 
%
% - Include phase scrambled images (to localize LOC) ?? 
% - Tools manipulative? ⇐ maybe?? Do people care?? No
% 
% ---- Stim type 2: Zebra stim pos localizer
% * Thin ring to cover the dot locations - zebra patterns (or checkerboard?)
% * Left location - zebra patterns
% * Right location -- zebra patterns
% 
% 'dotring'          = Thin (1-deg width) ring to cover the dot locations, iso eccentricity = 4 deg 
% 'single-dots'      = 16 images each containing one 1-deg diameter single dots, requires num to be 16.
% 'all-dots'         = 1 image with all 16 1-deg diameter single dot stimuli 
% 'circle-left'      = 4-deg diameter circle (for peripheral classic stimuli) positioned at 4 deg eccentricity, left from the fixation circle, on the horizontal meridian
% 'circle-right'     = 4-deg diameter circle (for peripheral classic stimuli) positioned at 4 deg eccentricity, right from the fixation circle, on the horizontal meridian
% 'circle-leftright' = two 4-deg diameter circles (for peripheral classic stimuli) positioned at 4 deg eccentricity, both left and right from the fixation circle, on the horizontal meridian
% 'square'           = Central 8.4-deg square location (for the NS stimuli) positioned in the center of the screen.
%
% ---- Stim type 3: hMT+ localizer
% FULL SCREEN (1080x1920 pixels)
% Static dots (0% coherence?) vs. moving dots (100% coherence?) (expanding & contracting dots + Fixation task?). 
% Presentation rate: 60 Hz
%
% EXAMPLE:
% params.disp = vcd_getDisplayParams('7TAS_BOLDSCREEN32');
% params.stim = vcd_getStimParams('disp_name','7TAS_BOLDSCREEN32');
% [floc_im, zebra_im] = vcd_create_afloc_stim(params, 'num', 1)


%% Parse inputs
p = inputParser;
p.addRequired('params'          , @isstruct); % params struct
p.addParameter('pixoffset'      , [0 0]   , @isnumeric);                           % [x,y] offset of center in pixels  default = no offset: [0 0] 
p.addParameter('store_images'   , false   , @islogical);                           % store images as PNG or not
p.addParameter('store_matfile'  , false   , @islogical);                           % store images as mat file or not
p.addParameter('save_dir'       , fullfile(vcd_rootPath,'workspaces', 'figs','afloc'), @ischar); % base folder to store PNG images
p.addParameter('stimfile'       , []      , @ischar);                              % mat file to store image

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
    
% deal with center offset
if isequal(pixoffset,[0 0]) || ~isempty(pixoffset)
    xc = params.disp.xc + pixoffset(1);
    yc = params.disp.yc + pixoffset(2);
else
    xc = params.disp.xc;
    yc = params.disp.yc;
end

if store_images && ~exist('save_dir','dir')
    mkdir(save_dir);
end

%% ***** Stim type 1: Gray scale fLOC images ***** 
% Note: OG stimuli for food category are 1080x1080 pixels, all other categories are 1024x1024 pixels
% Stimuli are resized to NS square (741x741 pixels) and squared to account
% for linearized BOLD screen.
pth_to_floc = fullfile(vcd_rootPath,'workspaces','stimuli','RAW','vcd_afloc','floc_stimuli');

[floc_im,floc_cat] = vcd_floc_im(params,'square_pix_val',true,'store_imgs',false,...
                        'pth_to_floc',pth_to_floc, 'store_imgs',store_images);

if store_matfile
    % store params in struct
    fprintf('[%s]: Storing images at matfile',mfilename);
    fname = 'afloc_floc';
    saveDir = fullfile(vcd_rootPath, 'workspaces','stimuli',params.disp.name,'localizer');
    if ~exist(saveDir,'dir'), mkdir(saveDir); end
    save(fullfile(saveDir,sprintf('%s_%s.mat',fname,datestr(now,30))),'floc_im','floc_cat','params','-v7.3');
end

%% ***** Stim type 2: VCD stim position zebra localizer *****
% zebra_im are made for 7TAS BOLD SCREEN: 1080x1080 pixels 
% Choose from: 'none','dotring','singledots','alldots','circleleft','circleright','circleleftright','square',
% 'inverted-dotring','inverted-singledots','inverted-alldots','inverted-circleleft','inverted-circleright','inverted-circleleftright','inverted-square'
stim_loc_type = {'dotring','circleleft','circleright','square','inverted-dotring','inverted-circleleft','inverted-circleright','inverted-square'};
num_images    = 144; % number of unique background images desired.  144 = same as fLoc
go_fullscreen = false;
if go_fullscreen
    zebra_cpf     = 2*params.disp.w_deg;  % cycles per field of view for zebra pattern. One cycle = 1 black-white reversal. Higher numbers = finer pattern.
else
    zebra_cpf     = 2*params.disp.h_deg;  % cycles per field of view for zebra pattern. One cycle = 1 black-white reversal. Higher numbers = finer pattern.
end
zebra_im      = cell(1,length(stim_loc_type));
pixoffset     = [0,0];
store_images  = true;
store_matfile = true;
for ii = 1:length(stim_loc_type)
    zebra_im{ii} = vcd_zebra_stim_pos(params, 'stimtype',stim_loc_type{ii}, ...
                  'pixoffset', pixoffset, 'zebra_cpf', zebra_cpf, ...
                  'num', num_images, 'store_imgs', store_images, ...
                  'fullscreen', go_fullscreen);
end

% Store images into one mat file
if store_matfile
    % store params in struct
    zebra_params  = struct('labels',{stim_loc_type},'num_images',num_images, ...
                            'zebra_cpf', zebra_cpf);

    fprintf('[%s]: Storing images',mfilename);
    fname = sprintf('zebra_stim_pos_cpf%02d%s',round(zebra_cpf),choose(go_fullscreen==1,'_full',''));
    saveDir = fullfile(vcd_rootPath, 'workspaces','stimuli',params.disp.name,'localizer');
    if ~exist(saveDir,'dir'), mkdir(saveDir); end
    save(fullfile(saveDir,sprintf('%s_%s.mat',fname,datestr(now,30))),'zebra_im','zebra_params','params','-v7.3');
end

%% ***** Stim type 3: hMT localizer 
% FULL SCREEN (1080x1920 pixels)
% Static dots (0% coherence?) vs. moving dots (100% coherence?) 
% (expanding & contracting dots + Fixation task?). 
% Presentation rate: 60 Hz for BOLDscreen native resolution 120 Hz
verbose = true;
store_images = true;
[hmt_im, dotlocs, rng_seed] = vcd_hMT_loc(params, 'verbose',verbose, 'store_images',store_images, 'nr_iterations', 18);


return

