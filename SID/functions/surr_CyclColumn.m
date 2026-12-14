%% Cyclic permutation of the rows of a 2D matrix
% Performs joint cyclic permutation of [ii] columns of 2D matrix (row n -> row n+shift, modulo N)
% on the observation matrix each embedding vector is moved as a whole

% B: 2D matrix (N*M), e.g. observation matrix
% ii: columns to permute jointly (default 1)
% minShift: minimum shift, shift in [minShift, N-minShift] (default 1)
% shift: fixed shift (optional)

function [B,shift] = surr_CyclColumn(B,ii,minShift,shift)

if ~exist('ii','var') || isempty(ii), ii=1; end
if ~exist('minShift','var') || isempty(minShift), minShift=1; end

N=size(B,1);
if ~exist('shift','var') || isempty(shift)
    if N-minShift < minShift
        error('surr_CyclColumn: minShift too large for N = %d rows', N);
    end
    shift=randi([minShift, N-minShift]);
end

B(:,ii) = circshift(B(:,ii),shift,1);

end
