# Modification history:
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Check optional ellipse orientation against an analytically rotated ellipse used in vector figures.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Separate Python check scope from independently completed native MATLAB experiments.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add reviewer-driven controlled validation, reproducible figures, and performance evaluation.
"""Small independent analytic/regression checks, run before research experiments."""
import json
from pathlib import Path
import numpy as np
import gudhi
from metrics import *
from geometry import *


def checks():
    points=np.array([[0.,0,0],[1,0,0],[3,0,0]])
    np.testing.assert_allclose(h0_diagram(points)[:,1],[1,2])
    s=gudhi.RipsComplex(points=points).create_simplex_tree(max_dimension=0)
    s.persistence()
    d=s.persistence_intervals_in_dimension(0)
    np.testing.assert_allclose(np.sort(d[np.isfinite(d[:,1]),1]),[1,2])
    theta=np.linspace(0,2*np.pi,100,endpoint=False)
    fit=fit_ellipse(np.c_[2*np.cos(theta)+.4,np.sin(theta)-.3])
    np.testing.assert_allclose(fit[0],[.4,-.3],atol=1e-8)
    np.testing.assert_allclose(np.sort(fit[1]),[1,2],atol=1e-8)
    angle=.61;rotation=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    rotated=np.c_[2*np.cos(theta),np.sin(theta)]@rotation.T+[.4,-.3]
    center,axes,orientation=fit_ellipse(rotated,return_rotation=True)
    reconstructed=(rotated-center)@orientation/axes
    np.testing.assert_allclose(np.sum(reconstructed**2,axis=1),1,atol=1e-8)
    np.testing.assert_allclose(center,fit_ellipse(rotated)[0],atol=1e-12)
    straight=np.array([[-1.,0,0],[0,0,0],[1,0,0]])
    folded=np.array([[-1.,0,0],[0,0,0],[-.9,0,0]])
    edges=np.array([[0,1],[1,2]])
    assert smoothness(straight,edges)[1] > smoothness(folded,edges)[1]
    base=np.array([[0.,0,0],[1,0,0],[1,1,0]])
    refined=np.vstack([np.c_[np.linspace(0,1,8),np.zeros(8),np.zeros(8)],
                       np.c_[np.ones(7),np.linspace(0,1,8)[1:],np.zeros(7)]])
    fine_edges=np.c_[np.arange(14),np.arange(1,15)]
    assert abs(smoothness(base,edges)[1]-smoothness(refined,fine_edges)[1])<1e-10
    v,f=cylinder_mesh()
    np.testing.assert_allclose(winding_number(v,f,[[0,0,0],[2,0,0]]),[1,0],atol=1e-8)
    assert components(straight,edges)==1 and components(straight,edges[:1])==2
    assert diagram_distances(h0_diagram(straight),h0_diagram(straight))==(0.,0.)
    result={'passed':True,'gudhi_version':gudhi.__version__,
        'legacy_max_dimension_zero_actual_dimension':s.dimension(),
        'checks':['MST against known lengths and GUDHI','ellipse center, axes and analytic rotation',
                  'hairpin ordering','edge subdivision invariance at fixed resampling scale',
                  'oriented winding reference','graph edge-cut components','identity diagram distance'],
        'matlab_status':'These checks validate Python metrics only; native extraction and correspondence audits are recorded separately. No MATLAB/Python metric equivalence claim.'}
    Path('data').mkdir(exist_ok=True)
    Path('data/metric_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))

if __name__=='__main__': checks()
