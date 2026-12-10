# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Re-extract checked repository point clouds and score their new skeletons with the revised diagnostics.
"""Prepare fixed observations and evaluate fresh exports from the native MATLAB extractor."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from metrics import (
    components, cross_section_centeredness, diagram_distances, h0_diagram,
    legacy_enclosure, original_filter_threshold, sample_graph, smoothness, summarize_local,
)

ROOT = Path(__file__).resolve().parent
SOURCES = {
    'horse': 'demo/Laplacian_based Contraction/data/horse_v1987.ply',
    'apple_tree': 'data/apple_tree_sampled.ply',
    'cave': 'data/cave_sampled.ply',
    'demo': 'data/pcd_4096.ply',
}
LABELS = {'horse':'Horse', 'apple_tree':'Apple tree', 'cave':'Cave section'}


def read_source(path):
    with path.open('rb') as stream:
        assert stream.readline().strip() == b'ply'
        encoding = stream.readline().split()[1]
        count = None
        properties = []
        vertices = False
        for line in stream:
            fields = line.split()
            if fields[:2] == [b'element', b'vertex']:
                count = int(fields[2])
                vertices = True
            elif fields[:1] == [b'element']:
                vertices = False
            elif vertices and fields[:1] == [b'property']:
                properties.append(fields[1:])
            elif fields == [b'end_header']:
                break
        assert count and [p[1] for p in properties[:3]] == [b'x', b'y', b'z']
        if encoding == b'ascii':
            points = np.loadtxt(stream, max_rows=count, usecols=(0, 1, 2))
        else:
            assert encoding == b'binary_little_endian' and all(p[0] == b'float' for p in properties)
            points = np.fromfile(stream, dtype='<f4', count=count*len(properties)).reshape(count, -1)[:, :3]
    points = np.asarray(points, float)
    assert points.shape == (count, 3) and np.isfinite(points).all()
    return points


def prepare(repo, run):
    run.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name, relative in SOURCES.items():
        source = repo / relative
        points = read_source(source)
        indices = np.arange(len(points))
        if len(points) > 4096:
            indices = np.sort(np.random.default_rng(0).choice(len(points), 4096, replace=False))
        observation = points[indices]
        lo, hi = observation.min(axis=0), observation.max(axis=0)
        observation = (observation - (hi + lo) / 2) * (1.6 / max(hi - lo))
        target = run / (name + '.ply')
        header = f'ply\nformat ascii 1.0\nelement vertex {len(observation)}\n'
        header += ''.join(f'property double {field}\n' for field in ('x', 'y', 'z', 'nx', 'ny', 'nz'))
        with target.open('w', encoding='ascii') as stream:
            stream.write(header + 'end_header\n')
            np.savetxt(stream, np.c_[observation, np.zeros_like(observation)], fmt='%.17g')
        manifest[name] = dict(source=relative, sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                              source_points=len(points), input_points=len(observation),
                              input_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    (run/'inputs.json').write_text(json.dumps(manifest, indent=2), encoding='utf8')


def read_export(path):
    names = ['original_points', 'contracted_points', 'vertices', 'edges']
    data = loadmat(path, variable_names=names)
    return [data[k] for k in names]


def plot_cases(cases, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(cases), figsize=(7.0, 2.45), layout='constrained')
    projections = {'horse': (1, 2), 'apple_tree': (0, 1), 'cave': (0, 1)}
    for ax, (name, surface, vertices, edges) in zip(axes, cases):
        horizontal, vertical = projections[name]
        ax.scatter(surface[:, horizontal], surface[:, vertical],
                   color='#77838d', alpha=.33, s=2.5, linewidths=0)
        for segment in vertices[edges]:
            ax.plot(segment[:, horizontal], segment[:, vertical], color='#a63e2d', linewidth=1.45)
        x_label, y_label = 'xyz'[horizontal], 'xyz'[vertical]
        ax.set(xlim=(-.86,.86), ylim=(-.86,.86), title=LABELS[name],
               xlabel=x_label, ylabel=y_label, xticks=(-.8, 0, .8), yticks=(-.8, 0, .8))
        ax.set_aspect('equal')
        ax.tick_params(labelsize=8)
    fig.savefig(output, bbox_inches='tight', pad_inches=.05)
    plt.close(fig)


def evaluate(run, output, figure):
    manifest = json.loads((run/'inputs.json').read_text(encoding='utf8'))
    rows = []
    cases = []
    for name, info in manifest.items():
        directory = run/name
        report = json.loads((directory/'report.json').read_text(encoding='utf8'))
        assert report['candidates'][0]['factor'] == .02 and report['candidates'][0]['passed'], report
        original, contracted, vertices, edges = read_export(directory/'factor_0.02.mat')
        target = run/(name+'.ply')
        assert info['input_sha256'] == hashlib.sha256(target.read_bytes()).hexdigest()
        assert np.allclose(original, read_source(target), rtol=0, atol=1e-14) and original.shape == contracted.shape
        assert np.isfinite(contracted).all() and np.isfinite(vertices).all()
        edges = np.asarray(edges, int).reshape(-1, 2)-1
        assert len(edges) and edges.min() >= 0 and edges.max() < len(vertices)
        diagonal = np.linalg.norm(np.ptp(original, axis=0))
        q, t = sample_graph(vertices, edges, 200)
        enclosure = summarize_local(legacy_enclosure(original, q))
        centre = summarize_local(cross_section_centeredness(original,q,t,.02*diagonal)[0])
        _, regularity = smoothness(vertices,edges,.02*diagonal)
        db, w1 = diagram_distances(h0_diagram(original),h0_diagram(contracted),original_filter_threshold(original))
        if name in LABELS:
            cases.append((name, original, vertices, edges))
        rows.append(dict(name=name, **info, vertices=len(vertices), edges=len(edges),
                         components=components(vertices, edges), db=db, w1=w1,
                         boundedness=enclosure['fraction'], centredness=centre['mean'],
                         valid_fraction=centre['valid_fraction'], regularity=regularity))
        print(rows[-1], flush=True)
    output.write_text(json.dumps(rows,indent=2,allow_nan=False,default=lambda x:x.item()),encoding='utf8')
    plot_cases(cases,figure)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','score'])
    parser.add_argument('--repo',type=Path)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=ROOT/'data/representative_objects.json')
    parser.add_argument('--figure',type=Path,default=ROOT/'figures/fig21_representative_objects.pdf')
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare(args.repo,args.run)
    else:
        evaluate(args.run,args.output,args.figure)


if __name__ == '__main__':
    main()
