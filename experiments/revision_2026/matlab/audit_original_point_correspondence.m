% Modification history:
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Compare exact provenance correspondence and nearest-surface mapping using the unchanged repository point-centredness function.
function audit_original_point_correspondence(repository_root,experiment_root)
source = fullfile(repository_root,'Centeredness','Skeletal_Point_Set');
expected = fullfile(source,'skeletal_centeredness.m');
assert(isfile(expected),'Original point-centredness source is missing.');
target = fullfile(experiment_root,'data','point_correspondence_audit');
if ~isfolder(target), mkdir(target); end
scenes = {'straight','bend','fork','loop'};
jobs = cell(80,2); index = 0;
for scene_index = 1:numel(scenes)
    for seed = 0:19
        index = index + 1;
        jobs(index,:) = {scenes{scene_index},seed};
    end
end
pool = gcp('nocreate'); owned = isempty(pool);
if owned
    cluster = parcluster('Processes');
    cluster.JobStorageLocation = fullfile(experiment_root,'data','original_matlab_pool');
    pool = parpool(cluster,4);
end
cleanup = onCleanup(@() close_owned_pool(pool,owned)); %#ok<NASGU>
futures = parallel.FevalFuture.empty(0,1);
for index = 1:size(jobs,1)
    futures(end+1) = parfeval(pool,@audit_case,1,source,experiment_root,jobs{index,1},jobs{index,2}); %#ok<AGROW>
end
summary = struct('completed_environments',0,'failed_environments',0,'finished',false, ...
    'metric_function',expected,'matlab_version',version,'workers',pool.NumWorkers);
write_json(fullfile(target,'status.json'),summary);
for index = 1:numel(futures)
    [~,outcome] = fetchNext(futures);
    summary.completed_environments = summary.completed_environments + 1;
    summary.failed_environments = summary.failed_environments + ~outcome.passed;
    summary.last_environment = outcome.label;
    write_json(fullfile(target,'status.json'),summary);
end
summary.finished = true;
write_json(fullfile(target,'status.json'),summary);
end

function outcome = audit_case(source,experiment_root,scene,seed)
old_path = path; old_rng = rng;
cleanup = onCleanup(@() restore_session(old_path,old_rng)); %#ok<NASGU>
addpath(source,'-begin');
assert(strcmp(which('skeletal_centeredness'),fullfile(source,'skeletal_centeredness.m')),'Unexpected point metric on path.');
label = sprintf('%s_%02d',scene,seed);
target = fullfile(experiment_root,'data','point_correspondence_audit');
outcome = struct('label',label,'passed',false);
try
    input = fullfile(experiment_root,'data','original_matlab',label,'factor_0.02.mat');
    data = load(input,'original_points','contracted_points');
    P = data.original_points; Q = data.contracted_points;
    assert(size(P,1)==size(Q,1),'Exact index provenance is not available.');
    neighbours = round(size(Q,1)*0.01);
    exact = skeletal_centeredness(P,Q,neighbours);
    nearest_indices = knnsearch(P,Q,'K',1);
    nearest = skeletal_centeredness(P(nearest_indices,:),Q,neighbours);
    save(fullfile(target,[label '.mat']),'exact','nearest','nearest_indices','neighbours','scene','seed','-v7');
    paired = isfinite(exact) & isfinite(nearest);
    row = struct('scene',scene,'seed',seed,'points',size(Q,1),'neighbours',neighbours, ...
        'exact_mean',mean(exact(isfinite(exact))),'nearest_mean',mean(nearest(isfinite(nearest))), ...
        'exact_valid_fraction',mean(isfinite(exact)),'nearest_valid_fraction',mean(isfinite(nearest)), ...
        'mean_absolute_difference',mean(abs(exact(paired)-nearest(paired))), ...
        'paired_mean_difference',mean(nearest(paired)-exact(paired)), ...
        'exact_above_075',mean(exact(isfinite(exact))>0.75),'nearest_above_075',mean(nearest(isfinite(nearest))>0.75));
    write_json(fullfile(target,[label '.json']),row);
    outcome.passed = true;
catch problem
    write_json(fullfile(target,[label '_failure.json']),struct('error',problem.message));
end
end

function write_json(filename,value)
fid = fopen(filename,'wt');
assert(fid>=0,'Cannot write audit output.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(value));
end

function close_owned_pool(pool,owned)
if owned && isvalid(pool), delete(pool); end
end

function restore_session(old_path,old_rng)
path(old_path); rng(old_rng);
end
