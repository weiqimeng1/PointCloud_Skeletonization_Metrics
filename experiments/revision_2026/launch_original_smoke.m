% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Resolve the original MATLAB source relative to the checkout.
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Launch one same-input smoke case in an existing licensed MATLAB desktop session without starting a replacement implementation.
run_local_smoke();

function run_local_smoke()
experiment_root = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(experiment_root));
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(experiment_root,'matlab'),'-begin');
run_original_matlab_batch(repository_root,experiment_root,{'straight'},0,'original_matlab_smoke');
end
