% Modification history:
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Require declared one-to-one source-index provenance while retaining the original point-centredness numerical kernel.
function values = point_centeredness_with_provenance(original, contracted, source_indices, neighbour_count)
% source_indices must be recorded by the extraction process, not inferred from
% nearest final coordinates. Index checks cannot prove the provenance is true.
if nargin < 3 || isempty(source_indices)
    error('SkeletonMetrics:CorrespondenceRequired','Explicit source-index provenance is required; no nearest-surface fallback is used.');
end
if nargin < 4, neighbour_count = round(size(contracted,1)*0.01); end
assert(isnumeric(original) && isnumeric(contracted) && size(original,2)==3 && size(contracted,2)==3, ...
    'SkeletonMetrics:InvalidInput','Expected numeric N-by-3 point arrays.');
assert(all(isfinite(original),'all') && all(isfinite(contracted),'all'), ...
    'SkeletonMetrics:InvalidInput','Point coordinates must be finite.');
source_indices = source_indices(:);
assert(numel(source_indices)==size(contracted,1) && all(isfinite(source_indices)) && ...
    all(source_indices==fix(source_indices)) && all(source_indices>=1) && ...
    all(source_indices<=size(original,1)) && numel(unique(source_indices))==numel(source_indices), ...
    'SkeletonMetrics:InvalidProvenance','Declare one unique original row per contracted point.');
assert(isscalar(neighbour_count) && isfinite(neighbour_count) && neighbour_count>=0 && neighbour_count==fix(neighbour_count), ...
    'SkeletonMetrics:InvalidInput','Neighbour count must be a nonnegative integer.');
if neighbour_count<10
    required = 10;
elseif neighbour_count>50
    required = 30;
else
    required = neighbour_count;
end
assert(size(contracted,1)>=required,'SkeletonMetrics:InsufficientSamples', ...
    'The original kernel needs at least %d points at this neighbour setting.',required);
values = skeletal_centeredness(original(source_indices,:),contracted,neighbour_count);
end
