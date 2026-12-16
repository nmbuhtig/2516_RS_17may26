                                                                                            
import sys, os, importlib, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import PyIRI
res = {'PyIRI': PyIRI.__version__ if hasattr(PyIRI, '__version__') else sys.argv[1]}
for coeff, urs in (('CCIR', 0), ('URSI', 1)):
    for st in ('10', '1'):
        os.environ['STEP_KM'] = st
        import generate_profile as g; importlib.reload(g)
        orig = g.ml.IRI_density_1day
        g.ml.IRI_density_1day = lambda *a, urs=urs, orig=orig: orig(*a[:-1], urs)
        hs = (1, 2.5, 5, 10, 20)
        W = {}
        for h in hs:
            c, grad, kap = g.profile(h)
            W[h] = float(np.trapezoid(kap, g.s*1e3)**2)
        g.ml.IRI_density_1day = orig
        res[f'{coeff}_step{st}km'] = W
        print(res['PyIRI'], coeff, st, ' '.join(f'{W[h]:.3e}' for h in hs),
              f'stencil spread {min(W.values())/W[5]:.3f}-{max(W.values())/W[5]:.3f}')
json.dump(res, open(f'final_checks_{res["PyIRI"]}.json', 'w'), indent=1)
