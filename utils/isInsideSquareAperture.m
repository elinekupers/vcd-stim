function inside = isInsideSquareAperture(pos, center, sz)
% 
% function in = isInsideSquareAperture(pos, center, radius)
% 
% checks if pos is inside a specified region
% 
% Input
%     pos       [x y] or two-column matrix 
%     center    the center of the square [x y]
%     sz        horizontal (and vertical) extent of the square [
%
% Output
%   inside      1 if pos is inside the aperture, 0 otherwise
% 
%
% History:
% 2024.12.12 Adapted from RandomDots code written by Roozbeh Kiani 09/26/07
% 2026.06.11 Converted to square aperture version.

n = size(pos,1);
d = abs(pos-repmat(center,n,1)) < repmat(sz,n,2);
inside = all(d,2);

end