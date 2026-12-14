%% Cyclic permutation of the rows of a 2D matrix
% Performs joint cyclic permutation of [ii] columns of 2D matrix: row n is
% moved to row n+s (modulo the number of rows N). Unlike surr_ShuffColumn,
% the order of the rows (serial dependence) is preserved.
% Applied to the observation matrix (surr_ObsMat), each embedding vector is
% moved as a whole, so no vector crosses the junction of the two ends of
% the series.

% B: 2D matrix (N*M), e.g. observation matrix
% ii: columns to permute jointly (indexes or logical, default 1)
% minShift: minimum shift, s drawn uniformly in [minShift, N-minShift] (default 1)
% s: fixed shift in place of the random one (optional, to enumerate all shifts)

function [B,s] = surr_CyclColumn(B,ii,minShift,s)

if ~exist('ii','var') || isempty(ii), ii=1; end
if ~exist('minShift','var') || isempty(minShift), minShift=1; end

N=size(B,1);
if ~exist('s','var') || isempty(s)
    if N-minShift < minShift, error('surr_CyclColumn: minShift too large for N = %d rows', N); end
    s=randi([minShift, N-minShift]);
end

B(:,ii) = circshift(B(:,ii),s,1);

end
