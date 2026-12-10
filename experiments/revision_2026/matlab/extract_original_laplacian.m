% Modification history:
% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Add a scoped batch wrapper for the repository's original MATLAB contraction and ROSA line extraction, without replacing their numerical implementation.
function reports = extract_original_laplacian(input_ply, result_directory, repository_root, seed, radius_factors)
if nargin < 4, seed = 0; end
if nargin < 5, radius_factors = [0.01, 0.02, 0.04]; end
original_path = path;
original_rng = rng;
cleanup = onCleanup(@() restore_session(original_path, original_rng)); %#ok<NASGU>
source_root = fullfile(repository_root, 'demo', 'Laplacian_based Contraction', 'src');
assert(isfolder(source_root), 'Original extraction source directory is missing.');
addpath(genpath(source_root), '-begin');
addpath(source_root, '-begin');
assert(strcmp(which('contraction_by_mesh_laplacian'), fullfile(source_root, 'contraction_by_mesh_laplacian.m')), 'Unexpected contraction implementation on the MATLAB path.');
assert(strcmp(which('rosa_lineextract'), fullfile(source_root, 'rosa_lineextract.m')), 'Unexpected curve-extraction implementation on the MATLAB path.');
assert(strcmp(which('GS'), fullfile(source_root, 'GS.m')), 'Unexpected GS implementation on the MATLAB path.');
if ~isfolder(result_directory), mkdir(result_directory); end
rng(seed, 'twister');
points = read_batch_ply(input_ply);
% The input file is exactly the normalized original.ply supplied to native L1.
% Do not independently renormalize it or alter its point support here.
assert(size(points,2)==3 && all(isfinite(points), 'all'), 'Invalid input coordinates.');
P.pts = points;
P.faces = [];
P.filename = input_ply;
P.npts = size(points,1);
P.radis = ones(P.npts,1);
[P.bbox, P.diameter] = GS.compute_bbox(P.pts);
P.k_knn = GS.compute_k_knn(P.npts);
options.USING_POINT_RING = GS.USING_POINT_RING;
info = struct('matlab_version', version, 'input', input_ply, 'source_root', source_root, ...
    'contraction_function', which('contraction_by_mesh_laplacian'), ...
    'curve_function', which('rosa_lineextract'), 'settings_function', which('GS'), ...
    'seed', seed, 'input_points', P.npts, 'independent_normalization', false);
info.pca_function = which('pca');
info.statistics_toolbox_licensed = license('test','Statistics_Toolbox');
write_text(fullfile(result_directory,'preflight.json'),jsonencode(info));
assert(~isempty(info.pca_function),'Original dependency pca is unavailable; no replacement PCA is substituted.');
assert(startsWith(info.pca_function,fullfile(matlabroot,'toolbox','stats'),'IgnoreCase',true), ...
    'PCA must resolve to the installed MathWorks Statistics toolbox, not a substitute implementation.');
timer = tic;
P.rings = compute_point_point_ring(P.pts, P.k_knn, []);
[P.cpts, iteration_count, initial_weight, attraction_weight, amplification] = contraction_by_mesh_laplacian(P, options);
contraction_seconds = toc(timer);
info.iterations = iteration_count;
info.initial_weight = initial_weight;
info.attraction_weight = attraction_weight;
info.amplification = amplification;
reports = cell(1, numel(radius_factors));
for index = 1:numel(radius_factors)
    factor = radius_factors(index);
    candidate = P;
    candidate.sample_radius = factor * P.diameter;
    report = struct('factor', factor, 'passed', false, 'contraction_seconds', contraction_seconds);
    try
        timer = tic;
        candidate = rosa_lineextract(candidate, candidate.sample_radius, 1);
        curve_seconds = toc(timer);
        valid = ~isnan(candidate.spls(:,1)); % Same export convention as demo/example.m.
        vertices = candidate.spls(valid,:);
        assert(all(isfinite(vertices), 'all'), 'Nonfinite exported curve coordinates.');
        adjacency = candidate.spls_adj(valid,valid);
        adjacency(1:size(adjacency,1)+1:end) = 0;
        [a,b] = find(triu(adjacency,1));
        edges = [a,b]; % MATLAB one-based indices, explicitly converted by Python.
        original_points = P.pts;
        contracted_points = P.cpts;
        filename = fullfile(result_directory, sprintf('factor_%g.mat', factor));
        save(filename, 'original_points', 'contracted_points', 'vertices', 'edges', ...
            'seed', 'factor', 'contraction_seconds', 'curve_seconds', 'info', '-v7');
        report.passed = ~isempty(edges);
        report.vertices = size(vertices,1);
        report.edges = size(edges,1);
        report.curve_seconds = curve_seconds;
        report.output = filename;
    catch problem
        report.error = getReport(problem, 'extended', 'hyperlinks', 'off');
    end
    reports{index} = report;
end
write_text(fullfile(result_directory, 'report.json'), jsonencode(struct('info',info,'candidates',{reports})));
end

function points = read_batch_ply(filename)
fid = fopen(filename,'rt');
assert(fid>=0, 'Cannot read input PLY.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
count = [];
while true
    line = fgetl(fid);
    assert(ischar(line), 'Incomplete ASCII PLY header.');
    if startsWith(line, 'element vertex '), count = sscanf(line, 'element vertex %d'); end
    if strcmp(strtrim(line), 'end_header'), break; end
end
assert(~isempty(count), 'Missing vertex count.');
columns = textscan(fid,'%f%f%f%f%f%f',count);
points = [columns{1}, columns{2}, columns{3}];
assert(size(points,1)==count, 'Truncated point input.');
end

function write_text(filename, contents)
fid = fopen(filename,'wt');
assert(fid>=0, 'Cannot write report.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',contents);
end

function restore_session(old_path, old_rng)
path(old_path);
rng(old_rng);
end
