% Modification history:
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Parallelize independent original-implementation trials with scoped worker paths, per-case logs and source-preserving parity validation.
function run_original_matlab_parallel(repository_root, experiment_root, scenes, seeds, run_name, workers)
if nargin < 3, scenes = {'straight','bend','fork','loop'}; end
if nargin < 4, seeds = 0:19; end
if nargin < 5, run_name = 'original_matlab'; end
if nargin < 6, workers = 4; end
assert(license('test','Distrib_Computing_Toolbox'),'Parallel Computing Toolbox is unavailable. Use the serial driver instead.');
target_root = fullfile(experiment_root,'data',run_name);
if ~isfolder(target_root), mkdir(target_root); end
pool = gcp('nocreate');
created_pool = isempty(pool);
if created_pool
    cluster = parcluster('Processes');
    storage = fullfile(experiment_root,'data','original_matlab_pool');
    if ~isfolder(storage), mkdir(storage); end
    cluster.JobStorageLocation = storage;
    pool = parpool(cluster,workers);
end
cleanup = onCleanup(@() close_owned_pool(pool,created_pool)); %#ok<NASGU>
status = struct('matlab_version',version,'workers',pool.NumWorkers,'scenes',{scenes}, ...
    'seeds',seeds,'completed_environments',0,'failed_environments',0,'finished',false);
write_status(target_root,status);
futures = parallel.FevalFuture.empty(0,1);
for scene_index = 1:numel(scenes)
    for seed = seeds
        futures(end+1) = parfeval(pool,@run_case,1,repository_root,experiment_root,scenes{scene_index},seed,run_name); %#ok<AGROW>
    end
end
for index = 1:numel(futures)
    [~,outcome] = fetchNext(futures);
    status.completed_environments = status.completed_environments + 1;
    status.failed_environments = status.failed_environments + ~outcome.passed;
    status.last_environment = outcome.label;
    write_status(target_root,status);
    fprintf('Original MATLAB worker: %s, passed=%d.\n',outcome.label,outcome.passed);
    drawnow;
end
status.finished = true;
write_status(target_root,status);
end

function outcome = run_case(repository_root,experiment_root,scene,seed,run_name)
old_path = path;
cleanup = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(fullfile(experiment_root,'matlab'),'-begin');
label = sprintf('%s_%02d',scene,seed);
target = fullfile(experiment_root,'data',run_name,label);
if ~isfolder(target), mkdir(target); end
input = fullfile(experiment_root,'data','navigation',label,'original.ply');
outcome = struct('label',label,'passed',false);
try
    if ~isfile(fullfile(target,'report.json'))
        console = evalc('extract_original_laplacian(input,target,repository_root,seed,[0.01,0.02,0.04]);');
        write_text(fullfile(target,'console.log'),console);
    end
    report = jsondecode(fileread(fullfile(target,'report.json')));
    if iscell(report.candidates)
        outcome.passed = all(cellfun(@(row) row.passed,report.candidates));
    else
        outcome.passed = all([report.candidates.passed]);
    end
catch problem
    write_text(fullfile(target,'error.log'),getReport(problem,'extended','hyperlinks','off'));
    write_text(fullfile(target,'failure.json'),jsonencode(struct('scene',scene,'seed',seed,'error',problem.message)));
end
end

function write_status(folder,status)
write_text(fullfile(folder,'batch_status.json'),jsonencode(status));
end

function write_text(filename,contents)
fid = fopen(filename,'wt');
assert(fid>=0,'Cannot write worker output.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',contents);
end

function close_owned_pool(pool,owned)
if owned && isvalid(pool), delete(pool); end
end
