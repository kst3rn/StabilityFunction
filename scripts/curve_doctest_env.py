"""Import-only diagnostic namespace for sage -t --environment=curve_doctest_env."""
import importlib, sys
from sage.all import *
for package, names in [
    ('curves', 'component_graphs genus3_reduction_types approximate_factors component_graphs_of_plane_curves cusp_resolution integral_plane_curves plane_curves plane_curves_valued'),
    ('stability','admissible_functions bruhat_tits_building extension_search parametric_optimization stability_function'),
    ('geometry_utils','transformations'), ('valuations','linear_valuations')]:
    for name in names.split():
        module = importlib.import_module('semistable_model.'+package+'.'+name)
        sys.modules[name] = module
        globals()[name] = module
        for key in vars(module):
            if type(getattr(module,key)).__name__ in ('type','function') and (getattr(getattr(module,key),'__module__',None)==module.__name__):
                globals()[key] = getattr(module,key)
from semistable_model.finite_schemes import FiniteScheme
