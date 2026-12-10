% Modification history:
% 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add opt-in per-query parallel evaluation while preserving the existing metric kernel.
function values = points_boundedness_parallel(surface, queries, useParallel)
% Requires the original points_boundedness.m on the MATLAB path.
% Native execution remains unverified while MATLAB fails to start on this host.
if nargin < 3
    useParallel = false;
end
if ~useParallel || ~license('test','Distrib_Computing_Toolbox')
    values = points_boundedness(surface, queries);
    return;
end
values = nan(size(queries,1),1);
sharedSurface = parallel.pool.Constant(surface);
cleanup = onCleanup(@() delete(sharedSurface)); %#ok<NASGU>
parfor index = 1:size(queries,1)
    values(index) = points_boundedness(sharedSurface.Value, queries(index,:));
end
end
