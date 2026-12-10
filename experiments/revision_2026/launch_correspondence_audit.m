% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Resolve the original MATLAB source relative to the checkout.
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Audit correspondence approximations after all original extraction results have been saved.
run_local_audit();

function run_local_audit()
experiment_root = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(experiment_root));
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(experiment_root,'matlab'),'-begin');
audit_original_point_correspondence(repository_root,experiment_root);
end
