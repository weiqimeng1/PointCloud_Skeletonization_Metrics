% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Resolve the original MATLAB source relative to the checkout.
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Run the saved serial-smoke input in an independent MATLAB worker before parallelizing the full original batch.
run_local_parity();

function run_local_parity()
experiment_root = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(experiment_root));
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(experiment_root,'matlab'),'-begin');
run_original_matlab_parallel(repository_root, ...
    experiment_root,{'straight'},0,'original_matlab_parallel_parity',4);
end
