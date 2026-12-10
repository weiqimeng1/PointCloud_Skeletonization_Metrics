% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Resolve the original MATLAB source relative to the checkout.
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Verify provenance guards against a saved native score without changing the original kernel.
run_local_validation();

function run_local_validation()
root = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(root));
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(root,'matlab'),'-begin');
addpath(fullfile(repository_root,'Centeredness','Skeletal_Point_Set'),'-begin');
input = load(fullfile(root,'data','original_matlab','straight_00','factor_0.02.mat'));
reference = load(fullfile(root,'data','point_correspondence_audit','straight_00.mat'));
N = size(input.contracted_points,1);
actual = point_centeredness_with_provenance(input.original_points,input.contracted_points,1:N,12);
maximum_difference = max(abs(actual-reference.exact));
assert(maximum_difference<=1e-12,'Valid provenance changed the original score.');
rejected = false;
try
    point_centeredness_with_provenance(input.original_points,input.contracted_points,ones(N,1),12);
catch problem
    rejected = strcmp(problem.identifier,'SkeletonMetrics:InvalidProvenance');
end
assert(rejected,'Many-to-one provenance was not rejected.');
result = struct('passed',true,'native_score_max_error',maximum_difference, ...
    'duplicate_mapping_rejected',rejected,'original_kernel_replaced',false,'matlab_version',version);
fid = fopen(fullfile(root,'data','provenance_wrapper_check.json'),'wt');
assert(fid>=0,'Cannot write validation record.');
file_cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(result));
end
