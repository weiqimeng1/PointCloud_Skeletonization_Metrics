% Modification history:
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Orchestrate exact repository MATLAB extraction on saved L1 input clouds while preserving the user's base workspace and path.
function run_original_matlab_batch(repository_root, experiment_root, scenes, seeds, run_name)
if nargin < 3, scenes = {'straight','bend','fork','loop'}; end
if nargin < 4, seeds = 0:19; end
if nargin < 5, run_name = 'original_matlab'; end
radius_factors = [0.01, 0.02, 0.04];
target_root = fullfile(experiment_root,'data',run_name);
if ~isfolder(target_root), mkdir(target_root); end
summary = struct('matlab_version',version,'repository_root',repository_root, ...
    'radius_factors',radius_factors,'scenes',{scenes},'seeds',seeds, ...
    'algorithm','Repository original contraction_by_mesh_laplacian + rosa_lineextract', ...
    'replacement_implementation',false,'completed_environments',0,'failed_environments',0);
write_json(fullfile(target_root,'batch_status.json'),summary);
for scene_index = 1:numel(scenes)
    scene = scenes{scene_index};
    for seed = seeds
        label = sprintf('%s_%02d',scene,seed);
        target = fullfile(target_root,label);
        if ~isfolder(target), mkdir(target); end
        input = fullfile(experiment_root,'data','navigation',label,'original.ply');
        assert(isfile(input),'Saved same-input PLY is missing: %s',input);
        if ~isfile(fullfile(target,'report.json'))
            timer = tic;
            try
                console = evalc('extract_original_laplacian(input,target,repository_root,seed,radius_factors);');
                write_log(fullfile(target,'console.log'),console);
            catch problem
                summary.failed_environments = summary.failed_environments + 1;
                write_log(fullfile(target,'error.log'),getReport(problem,'extended','hyperlinks','off'));
                write_json(fullfile(target,'failure.json'),struct('scene',scene,'seed',seed,'error',problem.message));
            end
            summary.last_elapsed_seconds = toc(timer);
        end
        summary.completed_environments = summary.completed_environments + 1;
        summary.last_environment = label;
        write_json(fullfile(target_root,'batch_status.json'),summary);
        fprintf('Original MATLAB: %s completed.\n',label);
        drawnow;
    end
end
summary.finished = true;
write_json(fullfile(target_root,'batch_status.json'),summary);
end

function write_json(filename,value)
write_log(filename,jsonencode(value));
end

function write_log(filename,text)
fid = fopen(filename,'wt');
assert(fid>=0,'Cannot write batch output.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end
