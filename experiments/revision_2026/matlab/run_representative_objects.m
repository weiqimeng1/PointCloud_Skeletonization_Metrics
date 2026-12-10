% Modification history:
% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Re-extract skeletons from the checked repository observations through the original MATLAB wrapper.
function run_representative_objects(repository_root, run_directory)
experiment_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(experiment_root,'matlab'),'-begin');
for name = ["horse","apple_tree","cave","demo"]
    fprintf('Extracting %s\n',name);
    extract_original_laplacian(fullfile(run_directory,name + ".ply"), ...
        fullfile(run_directory,name),repository_root,0,0.02);
end
end
