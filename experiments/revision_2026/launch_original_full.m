% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Resolve the original MATLAB source relative to the checkout.
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Launch the predeclared same-input original MATLAB batch after serial/worker graph-parity checks.
run_local_full();

function run_local_full()
experiment_root = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(experiment_root));
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(experiment_root,'matlab'),'-begin');
run_original_matlab_parallel(repository_root, ...
    experiment_root,{'straight','bend','fork','loop'},0:19,'original_matlab',4);
end
