"""
\file examples/haznicsx/tests/test_params.py
haznicsx (nanobind) version: the parameters are haznicsx.AMGParam. The SWIG
module's input_param has no haznicsx counterpart; the AMG entries of
input.dat are read with haznicsx_input.py.

Run from this directory:
    python3 test_params.py
"""
import haznicsx
from haznicsx import AMGParam

from haznicsx_input import amg_param_from_input, read_input


def print_param(param):
    for field in AMGParam.fields:
        print(f"  {field:20s} = {getattr(param, field)}")


print("AMG params with constructor that sets the HAZmath defaults")
amgparam = AMGParam()
print("amgparam type", type(amgparam))
print("amgparam fields", AMGParam.fields)
print(20*"-")
print("AMG param after init: ")
print_param(amgparam)
print(20*"-")

print("Setting AMG parameters via a dict")
d = {"print_level": 1, "maxit": 12, "cycle_type": haznicsx.V_CYCLE,
     "strong_coupled": 0.1}
amgparam2 = AMGParam.from_dict(d)
print("Checking some AMG parameters: ")
print(amgparam2.print_level, amgparam2.maxit, amgparam2.cycle_type, amgparam2.strong_coupled)
assert (amgparam2.print_level, amgparam2.maxit) == (1, 12)
assert amgparam2.cycle_type == haznicsx.V_CYCLE
assert amgparam2.strong_coupled == 0.1
print(20*"-")

print("Setting a parameter as an attribute")
amgparam.max_levels = 20
print(amgparam.max_levels)
assert amgparam.max_levels == 20
print(20*"-")

print("Setting AMG parameters from input.dat")
entries = read_input("input.dat")
print("gridfile in input.dat:", entries["gridfile"])
amgparam3 = amg_param_from_input(entries)
print(20*"-")
print("AMG param from input.dat: ")
print_param(amgparam3)
assert amgparam3.AMG_type == haznicsx.UA_AMG
assert amgparam3.cycle_type == haznicsx.W_CYCLE
assert amgparam3.max_levels == 20
assert amgparam3.maxit == 2
assert amgparam3.smoother == haznicsx.SMOOTHER_GS
assert amgparam3.relaxation == 1.2
assert amgparam3.coarse_solver == haznicsx.SOLVER_UMFPACK
assert amgparam3.strong_coupled == -0.05
print(20*"-")

print(" Testing input of wrong type, maxit is now float")
print(" !!! This should raise a TypeError !!! ")
try:
    AMGParam.from_dict({"print_level": 1, "maxit": 12.0})
except TypeError as err:
    print(" TypeError:", str(err).splitlines()[0])
else:
    raise RuntimeError("maxit = 12.0 was accepted")

print(" Testing an unknown parameter name")
print(" !!! This should raise an AttributeError !!! ")
try:
    AMGParam.from_dict({"trouble": 3})
except AttributeError as err:
    print(" AttributeError:", err)
else:
    raise RuntimeError("trouble = 3 was accepted")

del amgparam, amgparam2, amgparam3
