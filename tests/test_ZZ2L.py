"""
GCAD sign decompositions for the F polynomial of two-loop ZZ master integrals.
The integrals are from Agarwal et al. (2020), https://arxiv.org/abs/2011.15113.

Tests marked slow ran for more than 60 seconds but passed. 
Tests marked intractable ran for more than 300 seconds and were stopped.
"""

import ast
from pathlib import Path
import pytest
import sympy as sp
from gcad.gcad import GCAD, greedy_mods_order, greedy_t1_order, merge

s, t, mz2, mt2 = sp.symbols("s t mz2 mt2")
mass_values = {mt2: sp.Integer(1), mz2: sp.Rational(5, 18)}

# Loads a 2-loop master integral from the ZZ_integrals directory.
# Returns the F polynomial and the list of x variables.
def _load_integral(name):
    # All two-loop files supply F as literal ExponentiatedPolynomial data.    
    integrals_directory = Path(__file__).parent.joinpath("ZZ_integrals")
    tree = ast.parse((integrals_directory / (name + ".py")).read_text())
    polynomial = next(
        node.value for node in tree.body
        if isinstance(node, ast.Assign)
        and any(isinstance(target, ast.Name) and target.id == "F"
                for target in node.targets)
    )
    data = {
        keyword.arg: ast.literal_eval(keyword.value)
        for keyword in polynomial.keywords
    }
    symbols = [sp.Symbol(symbol) for symbol in data["polysymbols"]]
    xs = [x for x in symbols if x.name.startswith("x")]
    F = sp.Add(*(
        sp.sympify(coefficient) * \
            sp.prod(symbol**expo for symbol, expo in zip(symbols, expos))
        for expos, coefficient in zip(data["expolist"], data["coeffs"])
    ))
    return F.subs(mass_values), xs # insert mt2=1, mz2=5/18

# Run GCAD for F>0 and F<0 of a two-loop ZZ integral for s > 4mt2.
# The input is the filename of the master integral in ZZ_integrals.
def _run_integral(name):
    F, xs = _load_integral(name)
    domain = [s > 4, *(x > 0 for x in xs)]
    kinematics = [s] + ([t] if t in F.free_symbols else [])
    problem1 = [F < 0, *domain]
    problem2 = [F > 0, *domain]
    variables = greedy_mods_order(problem1, [kinematics, xs])
    merge(GCAD(problem1, variables))
    merge(GCAD(problem2, variables))

def test_finiteA_2_17_3_0__2_0_0_0_1_0_0_0_0():
    _run_integral("finiteA_2_17_3_0__2_0_0_0_1_0_0_0_0")

def test_finiteA_3_21_4_0__2_0_1_0_1_0_0_0_0():
    _run_integral("finiteA_3_21_4_0__2_0_1_0_1_0_0_0_0")

def test_finiteA_3_25_4_0__2_0_0_1_1_0_0_0_0():
    _run_integral("finiteA_3_25_4_0__2_0_0_1_1_0_0_0_0")

def test_finiteA_3_26_4_0__0_2_0_1_1_0_0_0_0():
    _run_integral("finiteA_3_26_4_0__0_2_0_1_1_0_0_0_0")

def test_finiteA_3_276_4_0__0_0_2_0_1_0_0_0_1():
    _run_integral("finiteA_3_276_4_0__0_0_2_0_1_0_0_0_1")

# def test_finiteA_3_276_5_0__0_0_3_0_1_0_0_0_1():
#     _run_integral("finiteA_3_276_5_0__0_0_3_0_1_0_0_0_1")

def test_finiteA_3_280_4_0__0_0_0_2_1_0_0_0_1():
    _run_integral("finiteA_3_280_4_0__0_0_0_2_1_0_0_0_1")

# def test_finiteA_3_280_5_0__0_0_0_3_1_0_0_0_1():
#     _run_integral("finiteA_3_280_5_0__0_0_0_3_1_0_0_0_1")

def test_finiteA_3_296_4_0__0_0_0_2_0_1_0_0_1():
    _run_integral("finiteA_3_296_4_0__0_0_0_2_0_1_0_0_1")

# def test_finiteA_3_296_5_0__0_0_0_3_0_1_0_0_1():
#     _run_integral("finiteA_3_296_5_0__0_0_0_3_0_1_0_0_1")

def test_finiteA_4_153_5_0__2_0_0_1_1_0_0_1_0():
    _run_integral("finiteA_4_153_5_0__2_0_0_1_1_0_0_1_0")

def test_finiteA_4_154_5_0__0_2_0_1_1_0_0_1_0():
    _run_integral("finiteA_4_154_5_0__0_2_0_1_1_0_0_1_0")

def test_finiteA_4_170_5_0__0_2_0_1_0_1_0_1_0():
    _run_integral("finiteA_4_170_5_0__0_2_0_1_0_1_0_1_0")

def test_finiteA_4_23_5_0__2_1_1_0_1_0_0_0_0():
    _run_integral("finiteA_4_23_5_0__2_1_1_0_1_0_0_0_0")

def test_finiteA_4_278_5_0__0_2_1_0_1_0_0_0_1():
    _run_integral("finiteA_4_278_5_0__0_2_1_0_1_0_0_0_1")

def test_finiteA_4_27_5_0__2_1_0_1_1_0_0_0_0():
    _run_integral("finiteA_4_27_5_0__2_1_0_1_1_0_0_0_0")

def test_finiteA_4_282_5_0__0_2_0_1_1_0_0_0_1():
    _run_integral("finiteA_4_282_5_0__0_2_0_1_1_0_0_0_1")

# def test_finiteA_4_282_6_0__0_3_0_1_1_0_0_0_1():
#     _run_integral("finiteA_4_282_6_0__0_3_0_1_1_0_0_0_1")

# def test_finiteA_4_282_7_0__0_4_0_1_1_0_0_0_1():
#     _run_integral("finiteA_4_282_7_0__0_4_0_1_1_0_0_0_1")

def test_finiteA_4_284_5_0__0_0_2_1_1_0_0_0_1():
    _run_integral("finiteA_4_284_5_0__0_0_2_1_1_0_0_0_1")

# def test_finiteA_4_284_6_0__0_0_3_1_1_0_0_0_1():
#     _run_integral("finiteA_4_284_6_0__0_0_3_1_1_0_0_0_1")

# def test_finiteA_4_284_7_0__0_0_4_1_1_0_0_0_1():
#     _run_integral("finiteA_4_284_7_0__0_0_4_1_1_0_0_0_1")

def test_finiteA_4_293_5_0__2_0_1_0_0_1_0_0_1():
    _run_integral("finiteA_4_293_5_0__2_0_1_0_0_1_0_0_1")

# def test_finiteA_4_293_6_0__3_0_1_0_0_1_0_0_1():
#     _run_integral("finiteA_4_293_6_0__3_0_1_0_0_1_0_0_1")

# def test_finiteA_4_293_7_0__4_0_1_0_0_1_0_0_1():
#     _run_integral("finiteA_4_293_7_0__4_0_1_0_0_1_0_0_1")

def test_finiteA_4_297_5_0__2_0_0_1_0_1_0_0_1():
    _run_integral("finiteA_4_297_5_0__2_0_0_1_0_1_0_0_1")

# def test_finiteA_4_297_6_0__3_0_0_1_0_1_0_0_1():
#     _run_integral("finiteA_4_297_6_0__3_0_0_1_0_1_0_0_1")

# def test_finiteA_4_297_7_0__4_0_0_1_0_1_0_0_1():
#     _run_integral("finiteA_4_297_7_0__4_0_0_1_0_1_0_0_1")

def test_finiteA_4_29_5_0__2_0_1_1_1_0_0_0_0():
    _run_integral("finiteA_4_29_5_0__2_0_1_1_1_0_0_0_0")

def test_finiteA_4_312_5_0__0_0_0_2_1_1_0_0_1():
    _run_integral("finiteA_4_312_5_0__0_0_0_2_1_1_0_0_1")

def test_finiteA_4_344_5_0__0_0_0_2_1_0_1_0_1():
    _run_integral("finiteA_4_344_5_0__0_0_0_2_1_0_1_0_1")

# def test_finiteA_4_344_6_0__0_0_0_3_1_0_1_0_1():
#     _run_integral("finiteA_4_344_6_0__0_0_0_3_1_0_1_0_1")

# def test_finiteA_4_344_7_0__0_0_0_4_1_0_1_0_1():
#     _run_integral("finiteA_4_344_7_0__0_0_0_4_1_0_1_0_1")

def test_finiteA_4_85_5_0__2_0_1_0_1_0_1_0_0():
    _run_integral("finiteA_4_85_5_0__2_0_1_0_1_0_1_0_0")

def test_finiteA_4_89_5_0__2_0_0_1_1_0_1_0_0():
    _run_integral("finiteA_4_89_5_0__2_0_0_1_1_0_1_0_0")

def test_finiteA_5_121_6_0__2_0_0_1_1_1_1_0_0():
    _run_integral("finiteA_5_121_6_0__2_0_0_1_1_1_1_0_0")

def test_finiteA_5_155_6_0__2_1_0_1_1_0_0_1_0():
    _run_integral("finiteA_5_155_6_0__2_1_0_1_1_0_0_1_0")

def test_finiteA_5_157_6_0__2_0_1_1_1_0_0_1_0():
    _run_integral("finiteA_5_157_6_0__2_0_1_1_1_0_0_1_0")

def test_finiteA_5_171_6_0__2_1_0_1_0_1_0_1_0():
    _run_integral("finiteA_5_171_6_0__2_1_0_1_0_1_0_1_0")

def test_finiteA_5_286_6_0__0_2_1_1_1_0_0_0_1():
    _run_integral("finiteA_5_286_6_0__0_2_1_1_1_0_0_0_1")

# def test_finiteA_5_286_7_0__0_3_1_1_1_0_0_0_1():
#     _run_integral("finiteA_5_286_7_0__0_3_1_1_1_0_0_0_1")

# def test_finiteA_5_286_9_0__0_5_1_1_1_0_0_0_1():
#     _run_integral("finiteA_5_286_9_0__0_5_1_1_1_0_0_0_1")

def test_finiteA_5_301_6_0__2_0_1_1_0_1_0_0_1():
    _run_integral("finiteA_5_301_6_0__2_0_1_1_0_1_0_0_1")

# def test_finiteA_5_301_7_0__3_0_1_1_0_1_0_0_1():
#     _run_integral("finiteA_5_301_7_0__3_0_1_1_0_1_0_0_1")

# def test_finiteA_5_301_8_0__4_0_1_1_0_1_0_0_1():
#     _run_integral("finiteA_5_301_8_0__4_0_1_1_0_1_0_0_1")

def test_finiteA_5_309_6_0__2_0_1_0_1_1_0_0_1():
    _run_integral("finiteA_5_309_6_0__2_0_1_0_1_1_0_0_1")

# def test_finiteA_5_309_7_0__3_0_1_0_1_1_0_0_1():
#     _run_integral("finiteA_5_309_7_0__3_0_1_0_1_1_0_0_1")

def test_finiteA_5_310_6_0__0_2_1_0_1_1_0_0_1():
    _run_integral("finiteA_5_310_6_0__0_2_1_0_1_1_0_0_1")

def test_finiteA_5_313_6_0__2_0_0_1_1_1_0_0_1():
    _run_integral("finiteA_5_313_6_0__2_0_0_1_1_1_0_0_1")

# def test_finiteA_5_313_7_0__3_0_0_1_1_1_0_0_1():
#     _run_integral("finiteA_5_313_7_0__3_0_0_1_1_1_0_0_1")

def test_finiteA_5_314_6_0__0_2_0_1_1_1_0_0_1():
    _run_integral("finiteA_5_314_6_0__0_2_0_1_1_1_0_0_1")

# def test_finiteA_5_314_7_0__0_3_0_1_1_1_0_0_1():
#     _run_integral("finiteA_5_314_7_0__0_3_0_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteA_5_316_10_0__0_0_6_1_1_1_0_0_1():
    _run_integral("finiteA_5_316_10_0__0_0_6_1_1_1_0_0_1")

# def test_finiteA_5_316_6_0__0_0_2_1_1_1_0_0_1():
#     _run_integral("finiteA_5_316_6_0__0_0_2_1_1_1_0_0_1")

# def test_finiteA_5_316_7_0__0_0_3_1_1_1_0_0_1():
#     _run_integral("finiteA_5_316_7_0__0_0_3_1_1_1_0_0_1")

# def test_finiteA_5_316_8_0__0_0_4_1_1_1_0_0_1():
#     _run_integral("finiteA_5_316_8_0__0_0_4_1_1_1_0_0_1")

# def test_finiteA_5_316_9_0__0_0_5_1_1_1_0_0_1():
#     _run_integral("finiteA_5_316_9_0__0_0_5_1_1_1_0_0_1")

def test_finiteA_5_31_6_0__2_1_1_1_1_0_0_0_0():
    _run_integral("finiteA_5_31_6_0__2_1_1_1_1_0_0_0_0")

def test_finiteA_5_345_6_0__2_0_0_1_1_0_1_0_1():
    _run_integral("finiteA_5_345_6_0__2_0_0_1_1_0_1_0_1")

# def test_finiteA_5_345_7_0__3_0_0_1_1_0_1_0_1():
#     _run_integral("finiteA_5_345_7_0__3_0_0_1_1_0_1_0_1")

# def test_finiteA_5_345_8_0__4_0_0_1_1_0_1_0_1():
#     _run_integral("finiteA_5_345_8_0__4_0_0_1_1_0_1_0_1")

# def test_finiteA_5_345_9_0__5_0_0_1_1_0_1_0_1():
#     _run_integral("finiteA_5_345_9_0__5_0_0_1_1_0_1_0_1")

@pytest.mark.slow
def test_finiteA_5_376_6_0__0_0_0_2_1_1_1_0_1():
    _run_integral("finiteA_5_376_6_0__0_0_0_2_1_1_1_0_1")

# def test_finiteA_5_376_7_0__0_0_0_3_1_1_1_0_1():
#     _run_integral("finiteA_5_376_7_0__0_0_0_3_1_1_1_0_1")

# def test_finiteA_5_376_8_0__0_0_0_4_1_1_1_0_1():
#     _run_integral("finiteA_5_376_8_0__0_0_0_4_1_1_1_0_1")

def test_finiteA_5_410_10_0__0_6_0_1_1_0_0_1_1():
    _run_integral("finiteA_5_410_10_0__0_6_0_1_1_0_0_1_1")

# def test_finiteA_5_410_6_0__0_2_0_1_1_0_0_1_1():
#     _run_integral("finiteA_5_410_6_0__0_2_0_1_1_0_0_1_1")

# def test_finiteA_5_410_7_0__0_3_0_1_1_0_0_1_1():
#     _run_integral("finiteA_5_410_7_0__0_3_0_1_1_0_0_1_1")

# def test_finiteA_5_410_8_0__0_4_0_1_1_0_0_1_1():
#     _run_integral("finiteA_5_410_8_0__0_4_0_1_1_0_0_1_1")

def test_finiteA_5_412_6_0__0_0_2_1_1_0_0_1_1():
    _run_integral("finiteA_5_412_6_0__0_0_2_1_1_0_0_1_1")

# def test_finiteA_5_412_7_0__0_0_3_1_1_0_0_1_1():
#     _run_integral("finiteA_5_412_7_0__0_0_3_1_1_0_0_1_1")

# def test_finiteA_5_412_9_0__0_0_5_1_1_0_0_1_1():
#     _run_integral("finiteA_5_412_9_0__0_0_5_1_1_0_0_1_1")

def test_finiteA_5_87_6_0__2_1_1_0_1_0_1_0_0():
    _run_integral("finiteA_5_87_6_0__2_1_1_0_1_0_1_0_0")

def test_finiteA_5_93_6_0__2_0_1_1_1_0_1_0_0():
    _run_integral("finiteA_5_93_6_0__2_0_1_1_1_0_1_0_0")

def test_finiteA_6_125_7_0__2_0_1_1_1_1_1_0_0():
    _run_integral("finiteA_6_125_7_0__2_0_1_1_1_1_1_0_0")

@pytest.mark.intractable
def test_finiteA_6_159_7_0__2_1_1_1_1_0_0_1_0():
    _run_integral("finiteA_6_159_7_0__2_1_1_1_1_0_0_1_0")

def test_finiteA_6_190_7_0__0_2_1_1_1_1_0_1_0():
    _run_integral("finiteA_6_190_7_0__0_2_1_1_1_1_0_1_0")

@pytest.mark.intractable
def test_finiteA_6_317_7_0__2_0_1_1_1_1_0_0_1():
    _run_integral("finiteA_6_317_7_0__2_0_1_1_1_1_0_0_1")

# def test_finiteA_6_317_8_0__3_0_1_1_1_1_0_0_1():
#     _run_integral("finiteA_6_317_8_0__3_0_1_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteA_6_318_7_0__0_2_1_1_1_1_0_0_1():
    _run_integral("finiteA_6_318_7_0__0_2_1_1_1_1_0_0_1")

# def test_finiteA_6_318_8_0__0_3_1_1_1_1_0_0_1():
#     _run_integral("finiteA_6_318_8_0__0_3_1_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteA_6_377_10_0__5_0_0_1_1_1_1_0_1():
    _run_integral("finiteA_6_377_10_0__5_0_0_1_1_1_1_0_1")

# def test_finiteA_6_377_7_0__2_0_0_1_1_1_1_0_1():
#     _run_integral("finiteA_6_377_7_0__2_0_0_1_1_1_1_0_1")

# def test_finiteA_6_377_8_0__3_0_0_1_1_1_1_0_1():
#     _run_integral("finiteA_6_377_8_0__3_0_0_1_1_1_1_0_1")

# def test_finiteA_6_377_9_0__4_0_0_1_1_1_1_0_1():
#     _run_integral("finiteA_6_377_9_0__4_0_0_1_1_1_1_0_1")

@pytest.mark.intractable
def test_finiteA_6_414_10_0__0_5_1_1_1_0_0_1_1():
    _run_integral("finiteA_6_414_10_0__0_5_1_1_1_0_0_1_1")

# def test_finiteA_6_414_7_0__0_2_1_1_1_0_0_1_1():
#     _run_integral("finiteA_6_414_7_0__0_2_1_1_1_0_0_1_1")

# def test_finiteA_6_414_8_0__0_3_1_1_1_0_0_1_1():
#     _run_integral("finiteA_6_414_8_0__0_3_1_1_1_0_0_1_1")

# def test_finiteA_6_414_9_0__0_4_1_1_1_0_0_1_1():
#     _run_integral("finiteA_6_414_9_0__0_4_1_1_1_0_0_1_1")

@pytest.mark.intractable
def test_finiteA_7_381_10_0__4_0_1_1_1_1_1_0_1():
    _run_integral("finiteA_7_381_10_0__4_0_1_1_1_1_1_0_1")

# def test_finiteA_7_381_11_0__5_0_1_1_1_1_1_0_1():
#     _run_integral("finiteA_7_381_11_0__5_0_1_1_1_1_1_0_1")

# def test_finiteA_7_381_8_0__2_0_1_1_1_1_1_0_1():
#     _run_integral("finiteA_7_381_8_0__2_0_1_1_1_1_1_0_1")

# def test_finiteA_7_381_9_0__3_0_1_1_1_1_1_0_1():
#     _run_integral("finiteA_7_381_9_0__3_0_1_1_1_1_1_0_1")

@pytest.mark.intractable
def test_finiteA_7_446_11_0__0_5_1_1_1_1_0_1_1():
    _run_integral("finiteA_7_446_11_0__0_5_1_1_1_1_0_1_1")

# def test_finiteA_7_446_8_0__0_2_1_1_1_1_0_1_1():
#     _run_integral("finiteA_7_446_8_0__0_2_1_1_1_1_0_1_1")

# def test_finiteA_7_446_9_0__0_3_1_1_1_1_0_1_1():
#     _run_integral("finiteA_7_446_9_0__0_3_1_1_1_1_0_1_1")

def test_finiteAx12_3_26_4_0__0_2_0_1_1_0_0_0_0():
    _run_integral("finiteAx12_3_26_4_0__0_2_0_1_1_0_0_0_0")

def test_finiteAx12_3_296_4_0__0_0_0_2_0_1_0_0_1():
    _run_integral("finiteAx12_3_296_4_0__0_0_0_2_0_1_0_0_1")

# def test_finiteAx12_3_296_5_0__0_0_0_3_0_1_0_0_1():
#     _run_integral("finiteAx12_3_296_5_0__0_0_0_3_0_1_0_0_1")

def test_finiteAx12_4_154_5_0__0_2_0_1_1_0_0_1_0():
    _run_integral("finiteAx12_4_154_5_0__0_2_0_1_1_0_0_1_0")

def test_finiteAx12_4_170_5_0__0_2_0_1_0_1_0_1_0():
    _run_integral("finiteAx12_4_170_5_0__0_2_0_1_0_1_0_1_0")

def test_finiteAx12_4_27_5_0__2_1_0_1_1_0_0_0_0():
    _run_integral("finiteAx12_4_27_5_0__2_1_0_1_1_0_0_0_0")

def test_finiteAx12_4_282_5_0__0_2_0_1_1_0_0_0_1():
    _run_integral("finiteAx12_4_282_5_0__0_2_0_1_1_0_0_0_1")

# def test_finiteAx12_4_282_6_0__0_3_0_1_1_0_0_0_1():
#     _run_integral("finiteAx12_4_282_6_0__0_3_0_1_1_0_0_0_1")

# def test_finiteAx12_4_282_7_0__0_4_0_1_1_0_0_0_1():
#     _run_integral("finiteAx12_4_282_7_0__0_4_0_1_1_0_0_0_1")

def test_finiteAx12_4_297_5_0__2_0_0_1_0_1_0_0_1():
    _run_integral("finiteAx12_4_297_5_0__2_0_0_1_0_1_0_0_1")

# def test_finiteAx12_4_297_6_0__3_0_0_1_0_1_0_0_1():
#     _run_integral("finiteAx12_4_297_6_0__3_0_0_1_0_1_0_0_1")

# def test_finiteAx12_4_297_7_0__4_0_0_1_0_1_0_0_1():
#     _run_integral("finiteAx12_4_297_7_0__4_0_0_1_0_1_0_0_1")

def test_finiteAx12_4_312_5_0__0_0_0_2_1_1_0_0_1():
    _run_integral("finiteAx12_4_312_5_0__0_0_0_2_1_1_0_0_1")

def test_finiteAx12_5_155_6_0__2_1_0_1_1_0_0_1_0():
    _run_integral("finiteAx12_5_155_6_0__2_1_0_1_1_0_0_1_0")

def test_finiteAx12_5_171_6_0__2_1_0_1_0_1_0_1_0():
    _run_integral("finiteAx12_5_171_6_0__2_1_0_1_0_1_0_1_0")

def test_finiteAx12_5_286_6_0__0_2_1_1_1_0_0_0_1():
    _run_integral("finiteAx12_5_286_6_0__0_2_1_1_1_0_0_0_1")

# def test_finiteAx12_5_286_7_0__0_3_1_1_1_0_0_0_1():
#     _run_integral("finiteAx12_5_286_7_0__0_3_1_1_1_0_0_0_1")

# def test_finiteAx12_5_286_9_0__0_5_1_1_1_0_0_0_1():
#     _run_integral("finiteAx12_5_286_9_0__0_5_1_1_1_0_0_0_1")

def test_finiteAx12_5_301_6_0__2_0_1_1_0_1_0_0_1():
    _run_integral("finiteAx12_5_301_6_0__2_0_1_1_0_1_0_0_1")

# def test_finiteAx12_5_301_7_0__3_0_1_1_0_1_0_0_1():
#     _run_integral("finiteAx12_5_301_7_0__3_0_1_1_0_1_0_0_1")

# def test_finiteAx12_5_301_8_0__4_0_1_1_0_1_0_0_1():
#     _run_integral("finiteAx12_5_301_8_0__4_0_1_1_0_1_0_0_1")

def test_finiteAx12_5_313_6_0__2_0_0_1_1_1_0_0_1():
    _run_integral("finiteAx12_5_313_6_0__2_0_0_1_1_1_0_0_1")

# def test_finiteAx12_5_313_7_0__3_0_0_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_313_7_0__3_0_0_1_1_1_0_0_1")

def test_finiteAx12_5_314_6_0__0_2_0_1_1_1_0_0_1():
    _run_integral("finiteAx12_5_314_6_0__0_2_0_1_1_1_0_0_1")

# def test_finiteAx12_5_314_7_0__0_3_0_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_314_7_0__0_3_0_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteAx12_5_316_10_0__0_0_6_1_1_1_0_0_1():
    _run_integral("finiteAx12_5_316_10_0__0_0_6_1_1_1_0_0_1")

# def test_finiteAx12_5_316_6_0__0_0_2_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_316_6_0__0_0_2_1_1_1_0_0_1")

# def test_finiteAx12_5_316_7_0__0_0_3_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_316_7_0__0_0_3_1_1_1_0_0_1")

# def test_finiteAx12_5_316_8_0__0_0_4_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_316_8_0__0_0_4_1_1_1_0_0_1")

# def test_finiteAx12_5_316_9_0__0_0_5_1_1_1_0_0_1():
#     _run_integral("finiteAx12_5_316_9_0__0_0_5_1_1_1_0_0_1")

def test_finiteAx12_5_31_6_0__2_1_1_1_1_0_0_0_0():
    _run_integral("finiteAx12_5_31_6_0__2_1_1_1_1_0_0_0_0")

def test_finiteAx12_5_376_6_0__0_0_0_2_1_1_1_0_1():
    _run_integral("finiteAx12_5_376_6_0__0_0_0_2_1_1_1_0_1")

# def test_finiteAx12_5_376_7_0__0_0_0_3_1_1_1_0_1():
#     _run_integral("finiteAx12_5_376_7_0__0_0_0_3_1_1_1_0_1")

# def test_finiteAx12_5_376_8_0__0_0_0_4_1_1_1_0_1():
#     _run_integral("finiteAx12_5_376_8_0__0_0_0_4_1_1_1_0_1")

def test_finiteAx12_5_410_10_0__0_6_0_1_1_0_0_1_1():
    _run_integral("finiteAx12_5_410_10_0__0_6_0_1_1_0_0_1_1")

# def test_finiteAx12_5_410_6_0__0_2_0_1_1_0_0_1_1():
#     _run_integral("finiteAx12_5_410_6_0__0_2_0_1_1_0_0_1_1")

# def test_finiteAx12_5_410_7_0__0_3_0_1_1_0_0_1_1():
#     _run_integral("finiteAx12_5_410_7_0__0_3_0_1_1_0_0_1_1")

# def test_finiteAx12_5_410_8_0__0_4_0_1_1_0_0_1_1():
#     _run_integral("finiteAx12_5_410_8_0__0_4_0_1_1_0_0_1_1")

@pytest.mark.intractable
def test_finiteAx12_6_159_7_0__2_1_1_1_1_0_0_1_0():
    _run_integral("finiteAx12_6_159_7_0__2_1_1_1_1_0_0_1_0")

def test_finiteAx12_6_190_7_0__0_2_1_1_1_1_0_1_0():
    _run_integral("finiteAx12_6_190_7_0__0_2_1_1_1_1_0_1_0")

@pytest.mark.intractable
def test_finiteAx12_6_317_7_0__2_0_1_1_1_1_0_0_1():
    _run_integral("finiteAx12_6_317_7_0__2_0_1_1_1_1_0_0_1")

# def test_finiteAx12_6_317_8_0__3_0_1_1_1_1_0_0_1():
#     _run_integral("finiteAx12_6_317_8_0__3_0_1_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteAx12_6_318_7_0__0_2_1_1_1_1_0_0_1():
    _run_integral("finiteAx12_6_318_7_0__0_2_1_1_1_1_0_0_1")

# def test_finiteAx12_6_318_8_0__0_3_1_1_1_1_0_0_1():
#     _run_integral("finiteAx12_6_318_8_0__0_3_1_1_1_1_0_0_1")

@pytest.mark.intractable
def test_finiteAx12_6_377_10_0__5_0_0_1_1_1_1_0_1():
    _run_integral("finiteAx12_6_377_10_0__5_0_0_1_1_1_1_0_1")

# def test_finiteAx12_6_377_7_0__2_0_0_1_1_1_1_0_1():
#     _run_integral("finiteAx12_6_377_7_0__2_0_0_1_1_1_1_0_1")

# def test_finiteAx12_6_377_8_0__3_0_0_1_1_1_1_0_1():
#     _run_integral("finiteAx12_6_377_8_0__3_0_0_1_1_1_1_0_1")

# def test_finiteAx12_6_377_9_0__4_0_0_1_1_1_1_0_1():
#     _run_integral("finiteAx12_6_377_9_0__4_0_0_1_1_1_1_0_1")

@pytest.mark.intractable
def test_finiteAx12_6_414_10_0__0_5_1_1_1_0_0_1_1():
    _run_integral("finiteAx12_6_414_10_0__0_5_1_1_1_0_0_1_1")

# def test_finiteAx12_6_414_7_0__0_2_1_1_1_0_0_1_1():
#     _run_integral("finiteAx12_6_414_7_0__0_2_1_1_1_0_0_1_1")

# def test_finiteAx12_6_414_8_0__0_3_1_1_1_0_0_1_1():
#     _run_integral("finiteAx12_6_414_8_0__0_3_1_1_1_0_0_1_1")

# def test_finiteAx12_6_414_9_0__0_4_1_1_1_0_0_1_1():
#     _run_integral("finiteAx12_6_414_9_0__0_4_1_1_1_0_0_1_1")

@pytest.mark.intractable
def test_finiteAx12_7_381_10_0__4_0_1_1_1_1_1_0_1():
    _run_integral("finiteAx12_7_381_10_0__4_0_1_1_1_1_1_0_1")

# def test_finiteAx12_7_381_11_0__5_0_1_1_1_1_1_0_1():
#     _run_integral("finiteAx12_7_381_11_0__5_0_1_1_1_1_1_0_1")

# def test_finiteAx12_7_381_8_0__2_0_1_1_1_1_1_0_1():
#     _run_integral("finiteAx12_7_381_8_0__2_0_1_1_1_1_1_0_1")

# def test_finiteAx12_7_381_9_0__3_0_1_1_1_1_1_0_1():
#     _run_integral("finiteAx12_7_381_9_0__3_0_1_1_1_1_1_0_1")

@pytest.mark.intractable
def test_finiteAx12_7_446_11_0__0_5_1_1_1_1_0_1_1():
    _run_integral("finiteAx12_7_446_11_0__0_5_1_1_1_1_0_1_1")

# def test_finiteAx12_7_446_8_0__0_2_1_1_1_1_0_1_1():
#     _run_integral("finiteAx12_7_446_8_0__0_2_1_1_1_1_0_1_1")

# def test_finiteAx12_7_446_9_0__0_3_1_1_1_1_0_1_1():
#     _run_integral("finiteAx12_7_446_9_0__0_3_1_1_1_1_0_1_1")

def test_finiteB_3_21_4_0__2_0_1_0_1_0_0_0_0():
    _run_integral("finiteB_3_21_4_0__2_0_1_0_1_0_0_0_0")

def test_finiteB_4_197_5_0__2_0_1_0_0_0_1_1_0():
    _run_integral("finiteB_4_197_5_0__2_0_1_0_0_0_1_1_0")

def test_finiteB_4_277_5_0__2_0_1_0_1_0_0_0_1():
    _run_integral("finiteB_4_277_5_0__2_0_1_0_1_0_0_0_1")

# def test_finiteB_4_277_6_0__3_0_1_0_1_0_0_0_1():
#     _run_integral("finiteB_4_277_6_0__3_0_1_0_1_0_0_0_1")

# def test_finiteB_4_277_7_0__4_0_1_0_1_0_0_0_1():
#     _run_integral("finiteB_4_277_7_0__4_0_1_0_1_0_0_0_1")

def test_finiteB_4_85_5_0__2_0_1_0_1_0_1_0_0():
    _run_integral("finiteB_4_85_5_0__2_0_1_0_1_0_1_0_0")

def test_finiteB_5_213_6_0__2_0_1_0_1_0_1_1_0():
    _run_integral("finiteB_5_213_6_0__2_0_1_0_1_0_1_1_0")

def test_finiteB_5_279_6_0__2_1_1_0_1_0_0_0_1():
    _run_integral("finiteB_5_279_6_0__2_1_1_0_1_0_0_0_1")

# def test_finiteB_5_279_7_0__3_1_1_0_1_0_0_0_1():
#     _run_integral("finiteB_5_279_7_0__3_1_1_0_1_0_0_0_1")

def test_finiteB_5_339_6_0__2_1_0_0_1_0_1_0_1():
    _run_integral("finiteB_5_339_6_0__2_1_0_0_1_0_1_0_1")

# def test_finiteB_5_339_8_0__4_1_0_0_1_0_1_0_1():
#     _run_integral("finiteB_5_339_8_0__4_1_0_0_1_0_1_0_1")

# def test_finiteB_5_339_9_0__5_1_0_0_1_0_1_0_1():
#     _run_integral("finiteB_5_339_9_0__5_1_0_0_1_0_1_0_1")

def test_finiteB_5_341_6_0__2_0_1_0_1_0_1_0_1():
    _run_integral("finiteB_5_341_6_0__2_0_1_0_1_0_1_0_1")

# def test_finiteB_5_341_7_0__3_0_1_0_1_0_1_0_1():
#     _run_integral("finiteB_5_341_7_0__3_0_1_0_1_0_1_0_1")

# def test_finiteB_5_341_8_0__4_0_1_0_1_0_1_0_1():
#     _run_integral("finiteB_5_341_8_0__4_0_1_0_1_0_1_0_1")

def test_finiteB_5_453_6_0__2_0_1_0_0_0_1_1_1():
    _run_integral("finiteB_5_453_6_0__2_0_1_0_0_0_1_1_1")

def test_finiteB_6_343_7_0__2_1_1_0_1_0_1_0_1():
    _run_integral("finiteB_6_343_7_0__2_1_1_0_1_0_1_0_1")

# def test_finiteB_6_343_9_0__4_1_1_0_1_0_1_0_1():
#     _run_integral("finiteB_6_343_9_0__4_1_1_0_1_0_1_0_1")

def test_finiteB_6_469_7_0__2_0_1_0_1_0_1_1_1():
    _run_integral("finiteB_6_469_7_0__2_0_1_0_1_0_1_1_1")

@pytest.mark.intractable
def test_finiteB_7_471_13_0__7_1_1_0_1_0_1_1_1():
    _run_integral("finiteB_7_471_13_0__7_1_1_0_1_0_1_1_1")

# def test_finiteB_7_471_14_0__8_1_1_0_1_0_1_1_1():
#     _run_integral("finiteB_7_471_14_0__8_1_1_0_1_0_1_1_1")

# def test_finiteB_7_471_15_0__9_1_1_0_1_0_1_1_1():
#     _run_integral("finiteB_7_471_15_0__9_1_1_0_1_0_1_1_1")

# def test_finiteB_7_471_9_0__3_1_1_0_1_0_1_1_1():
#     _run_integral("finiteB_7_471_9_0__3_1_1_0_1_0_1_1_1")

def test_finiteBx12_5_279_6_0__2_1_1_0_1_0_0_0_1():
    _run_integral("finiteBx12_5_279_6_0__2_1_1_0_1_0_0_0_1")

# def test_finiteBx12_5_279_7_0__3_1_1_0_1_0_0_0_1():
#     _run_integral("finiteBx12_5_279_7_0__3_1_1_0_1_0_0_0_1")

def test_finiteBx12_5_339_6_0__2_1_0_0_1_0_1_0_1():
    _run_integral("finiteBx12_5_339_6_0__2_1_0_0_1_0_1_0_1")

# def test_finiteBx12_5_339_8_0__4_1_0_0_1_0_1_0_1():
#     _run_integral("finiteBx12_5_339_8_0__4_1_0_0_1_0_1_0_1")

# def test_finiteBx12_5_339_9_0__5_1_0_0_1_0_1_0_1():
#     _run_integral("finiteBx12_5_339_9_0__5_1_0_0_1_0_1_0_1")

def test_finiteBx12_6_343_7_0__2_1_1_0_1_0_1_0_1():
    _run_integral("finiteBx12_6_343_7_0__2_1_1_0_1_0_1_0_1")

# def test_finiteBx12_6_343_9_0__4_1_1_0_1_0_1_0_1():
#     _run_integral("finiteBx12_6_343_9_0__4_1_1_0_1_0_1_0_1")

@pytest.mark.intractable
def test_finiteBx12_7_471_13_0__7_1_1_0_1_0_1_1_1():
    _run_integral("finiteBx12_7_471_13_0__7_1_1_0_1_0_1_1_1")

# def test_finiteBx12_7_471_14_0__8_1_1_0_1_0_1_1_1():
#     _run_integral("finiteBx12_7_471_14_0__8_1_1_0_1_0_1_1_1")

# def test_finiteBx12_7_471_15_0__9_1_1_0_1_0_1_1_1():
#     _run_integral("finiteBx12_7_471_15_0__9_1_1_0_1_0_1_1_1")

# def test_finiteBx12_7_471_9_0__3_1_1_0_1_0_1_1_1():
#     _run_integral("finiteBx12_7_471_9_0__3_1_1_0_1_0_1_1_1")

def test_finiteC_5_158_6_0__0_2_1_1_1_0_0_1_0():
    _run_integral("finiteC_5_158_6_0__0_2_1_1_1_0_0_1_0")

# def test_finiteC_5_158_7_0__0_3_1_1_1_0_0_1_0():
#     _run_integral("finiteC_5_158_7_0__0_3_1_1_1_0_0_1_0")

# def test_finiteC_5_158_8_0__0_4_1_1_1_0_0_1_0():
#     _run_integral("finiteC_5_158_8_0__0_4_1_1_1_0_0_1_0")

@pytest.mark.intractable
def test_finiteC_5_214_10_0__0_6_1_0_1_0_1_1_0():
    _run_integral("finiteC_5_214_10_0__0_6_1_0_1_0_1_1_0")

# def test_finiteC_5_214_11_0__0_7_1_0_1_0_1_1_0():
#     _run_integral("finiteC_5_214_11_0__0_7_1_0_1_0_1_1_0")

# def test_finiteC_5_214_6_0__0_2_1_0_1_0_1_1_0():
#     _run_integral("finiteC_5_214_6_0__0_2_1_0_1_0_1_1_0")

# def test_finiteC_5_214_7_0__0_3_1_0_1_0_1_1_0():
#     _run_integral("finiteC_5_214_7_0__0_3_1_0_1_0_1_1_0")

# def test_finiteC_5_214_8_0__0_4_1_0_1_0_1_1_0():
#     _run_integral("finiteC_5_214_8_0__0_4_1_0_1_0_1_1_0")

def test_finiteC_5_227_6_0__2_1_0_0_0_1_1_1_0():
    _run_integral("finiteC_5_227_6_0__2_1_0_0_0_1_1_1_0")

# def test_finiteC_5_227_7_0__3_1_0_0_0_1_1_1_0():
#     _run_integral("finiteC_5_227_7_0__3_1_0_0_0_1_1_1_0")

# def test_finiteC_5_227_9_0__5_1_0_0_0_1_1_1_0():
#     _run_integral("finiteC_5_227_9_0__5_1_0_0_0_1_1_1_0")

def test_finiteC_5_31_6_0__2_1_1_1_1_0_0_0_0():
    _run_integral("finiteC_5_31_6_0__2_1_1_1_1_0_0_0_0")

def test_finiteC_5_412_6_0__0_0_2_1_1_0_0_1_1():
    _run_integral("finiteC_5_412_6_0__0_0_2_1_1_0_0_1_1")

# def test_finiteC_5_412_8_0__0_0_4_1_1_0_0_1_1():
#     _run_integral("finiteC_5_412_8_0__0_0_4_1_1_0_0_1_1")

# def test_finiteC_5_412_9_0__0_0_5_1_1_0_0_1_1():
#     _run_integral("finiteC_5_412_9_0__0_0_5_1_1_0_0_1_1")

@pytest.mark.intractable
def test_finiteC_6_215_11_0__6_1_1_0_1_0_1_1_0():
    _run_integral("finiteC_6_215_11_0__6_1_1_0_1_0_1_1_0")

# def test_finiteC_6_215_7_0__2_1_1_0_1_0_1_1_0():
#     _run_integral("finiteC_6_215_7_0__2_1_1_0_1_0_1_1_0")

# def test_finiteC_6_215_8_0__3_1_1_0_1_0_1_1_0():
#     _run_integral("finiteC_6_215_8_0__3_1_1_0_1_0_1_1_0")

# def test_finiteC_6_215_9_0__4_1_1_0_1_0_1_1_0():
#     _run_integral("finiteC_6_215_9_0__4_1_1_0_1_0_1_1_0")

@pytest.mark.intractable
def test_finiteC_6_231_7_0__2_1_1_0_0_1_1_1_0():
    _run_integral("finiteC_6_231_7_0__2_1_1_0_0_1_1_1_0")

# def test_finiteC_6_231_8_0__3_1_1_0_0_1_1_1_0():
#     _run_integral("finiteC_6_231_8_0__3_1_1_0_0_1_1_1_0")

def test_finiteC_6_438_7_0__0_2_1_0_1_1_0_1_1():
    _run_integral("finiteC_6_438_7_0__0_2_1_0_1_1_0_1_1")

@pytest.mark.intractable
def test_finiteC_6_470_10_0__0_5_1_0_1_0_1_1_1():
    _run_integral("finiteC_6_470_10_0__0_5_1_0_1_0_1_1_1")

# def test_finiteC_6_470_11_0__0_6_1_0_1_0_1_1_1():
#     _run_integral("finiteC_6_470_11_0__0_6_1_0_1_0_1_1_1")

# def test_finiteC_6_470_12_0__0_7_1_0_1_0_1_1_1():
#     _run_integral("finiteC_6_470_12_0__0_7_1_0_1_0_1_1_1")

# def test_finiteC_6_470_7_0__0_2_1_0_1_0_1_1_1():
#     _run_integral("finiteC_6_470_7_0__0_2_1_0_1_0_1_1_1")

# def test_finiteC_6_470_8_0__0_3_1_0_1_0_1_1_1():
#     _run_integral("finiteC_6_470_8_0__0_3_1_0_1_0_1_1_1")

# def test_finiteC_6_470_9_0__0_4_1_0_1_0_1_1_1():
#     _run_integral("finiteC_6_470_9_0__0_4_1_0_1_0_1_1_1")

@pytest.mark.intractable
def test_finiteC_6_476_10_0__0_0_5_1_1_0_1_1_1():
    _run_integral("finiteC_6_476_10_0__0_0_5_1_1_0_1_1_1")

# def test_finiteC_6_476_11_0__0_0_6_1_1_0_1_1_1():
#     _run_integral("finiteC_6_476_11_0__0_0_6_1_1_0_1_1_1")

# def test_finiteC_6_476_7_0__0_0_2_1_1_0_1_1_1():
#     _run_integral("finiteC_6_476_7_0__0_0_2_1_1_0_1_1_1")

# def test_finiteC_6_476_9_0__0_0_4_1_1_0_1_1_1():
#     _run_integral("finiteC_6_476_9_0__0_0_4_1_1_0_1_1_1")

@pytest.mark.intractable
def test_finiteC_6_95_7_0__2_1_1_1_1_0_1_0_0():
    _run_integral("finiteC_6_95_7_0__2_1_1_1_1_0_1_0_0")

@pytest.mark.intractable
def test_finiteC_7_247_10_0__4_1_1_0_1_1_1_1_0():
    _run_integral("finiteC_7_247_10_0__4_1_1_0_1_1_1_1_0")

# def test_finiteC_7_247_8_0__2_1_1_0_1_1_1_1_0():
#     _run_integral("finiteC_7_247_8_0__2_1_1_0_1_1_1_1_0")

# def test_finiteC_7_247_9_0__3_1_1_0_1_1_1_1_0():
#     _run_integral("finiteC_7_247_9_0__3_1_1_0_1_1_1_1_0")

@pytest.mark.intractable
def test_finiteC_7_478_10_0__0_4_1_1_1_0_1_1_1():
    _run_integral("finiteC_7_478_10_0__0_4_1_1_1_0_1_1_1")

# def test_finiteC_7_478_14_0__0_8_1_1_1_0_1_1_1():
#     _run_integral("finiteC_7_478_14_0__0_8_1_1_1_0_1_1_1")

# def test_finiteC_7_478_16_0__0_10_1_1_1_0_1_1_1():
#     _run_integral("finiteC_7_478_16_0__0_10_1_1_1_0_1_1_1")

# def test_finiteC_7_478_8_0__0_2_1_1_1_0_1_1_1():
#     _run_integral("finiteC_7_478_8_0__0_2_1_1_1_0_1_1_1")

# def test_finiteC_7_478_9_0__0_3_1_1_1_0_1_1_1():
#     _run_integral("finiteC_7_478_9_0__0_3_1_1_1_0_1_1_1")

def test_finiteCx12_5_158_6_0__0_2_1_1_1_0_0_1_0():
    _run_integral("finiteCx12_5_158_6_0__0_2_1_1_1_0_0_1_0")

# def test_finiteCx12_5_158_7_0__0_3_1_1_1_0_0_1_0():
#     _run_integral("finiteCx12_5_158_7_0__0_3_1_1_1_0_0_1_0")

# def test_finiteCx12_5_158_8_0__0_4_1_1_1_0_0_1_0():
#     _run_integral("finiteCx12_5_158_8_0__0_4_1_1_1_0_0_1_0")

@pytest.mark.intractable
def test_finiteCx12_6_215_11_0__6_1_1_0_1_0_1_1_0():
    _run_integral("finiteCx12_6_215_11_0__6_1_1_0_1_0_1_1_0")

# def test_finiteCx12_6_215_7_0__2_1_1_0_1_0_1_1_0():
#     _run_integral("finiteCx12_6_215_7_0__2_1_1_0_1_0_1_1_0")

# def test_finiteCx12_6_215_8_0__3_1_1_0_1_0_1_1_0():
#     _run_integral("finiteCx12_6_215_8_0__3_1_1_0_1_0_1_1_0")

# def test_finiteCx12_6_215_9_0__4_1_1_0_1_0_1_1_0():
#     _run_integral("finiteCx12_6_215_9_0__4_1_1_0_1_0_1_1_0")

@pytest.mark.intractable
def test_finiteCx12_6_231_7_0__2_1_1_0_0_1_1_1_0():
    _run_integral("finiteCx12_6_231_7_0__2_1_1_0_0_1_1_1_0")

# def test_finiteCx12_6_231_8_0__3_1_1_0_0_1_1_1_0():
#     _run_integral("finiteCx12_6_231_8_0__3_1_1_0_0_1_1_1_0")

@pytest.mark.slow
def test_finiteCx12_6_438_7_0__0_2_1_0_1_1_0_1_1():
    _run_integral("finiteCx12_6_438_7_0__0_2_1_0_1_1_0_1_1")

@pytest.mark.intractable
def test_finiteCx12_6_476_10_0__0_0_5_1_1_0_1_1_1():
    _run_integral("finiteCx12_6_476_10_0__0_0_5_1_1_0_1_1_1")

# def test_finiteCx12_6_476_11_0__0_0_6_1_1_0_1_1_1():
#     _run_integral("finiteCx12_6_476_11_0__0_0_6_1_1_0_1_1_1")

# def test_finiteCx12_6_476_7_0__0_0_2_1_1_0_1_1_1():
#     _run_integral("finiteCx12_6_476_7_0__0_0_2_1_1_0_1_1_1")

# def test_finiteCx12_6_476_9_0__0_0_4_1_1_0_1_1_1():
#     _run_integral("finiteCx12_6_476_9_0__0_0_4_1_1_0_1_1_1")

@pytest.mark.intractable
def test_finiteCx12_7_247_10_0__4_1_1_0_1_1_1_1_0():
    _run_integral("finiteCx12_7_247_10_0__4_1_1_0_1_1_1_1_0")

# def test_finiteCx12_7_247_8_0__2_1_1_0_1_1_1_1_0():
#     _run_integral("finiteCx12_7_247_8_0__2_1_1_0_1_1_1_1_0")

# def test_finiteCx12_7_247_9_0__3_1_1_0_1_1_1_1_0():
#     _run_integral("finiteCx12_7_247_9_0__3_1_1_0_1_1_1_1_0")

@pytest.mark.intractable
def test_finiteCx12_7_478_10_0__0_4_1_1_1_0_1_1_1():
    _run_integral("finiteCx12_7_478_10_0__0_4_1_1_1_0_1_1_1")

# def test_finiteCx12_7_478_14_0__0_8_1_1_1_0_1_1_1():
#     _run_integral("finiteCx12_7_478_14_0__0_8_1_1_1_0_1_1_1")

# def test_finiteCx12_7_478_16_0__0_10_1_1_1_0_1_1_1():
#     _run_integral("finiteCx12_7_478_16_0__0_10_1_1_1_0_1_1_1")

# def test_finiteCx12_7_478_8_0__0_2_1_1_1_0_1_1_1():
#     _run_integral("finiteCx12_7_478_8_0__0_2_1_1_1_0_1_1_1")

# def test_finiteCx12_7_478_9_0__0_3_1_1_1_0_1_1_1():
#     _run_integral("finiteCx12_7_478_9_0__0_3_1_1_1_0_1_1_1")

def test_finiteD_6_219_7_0__2_1_0_1_1_0_1_1_0():
    _run_integral("finiteD_6_219_7_0__2_1_0_1_1_0_1_1_0")

@pytest.mark.intractable
def test_finiteD_6_373_7_0__2_0_1_0_1_1_1_0_1():
    _run_integral("finiteD_6_373_7_0__2_0_1_0_1_1_1_0_1")

# def test_finiteD_6_373_9_0__4_0_1_0_1_1_1_0_1():
#     _run_integral("finiteD_6_373_9_0__4_0_1_0_1_1_1_0_1")

@pytest.mark.intractable
def test_finiteD_7_251_12_0__6_1_0_1_1_1_1_1_0():
    _run_integral("finiteD_7_251_12_0__6_1_0_1_1_1_1_1_0")

# def test_finiteD_7_251_14_0__8_1_0_1_1_1_1_1_0():
#     _run_integral("finiteD_7_251_14_0__8_1_0_1_1_1_1_1_0")

# def test_finiteD_7_251_15_0__9_1_0_1_1_1_1_1_0():
#     _run_integral("finiteD_7_251_15_0__9_1_0_1_1_1_1_1_0")

# def test_finiteD_7_251_16_0__10_1_0_1_1_1_1_1_0():
#     _run_integral("finiteD_7_251_16_0__10_1_0_1_1_1_1_1_0")

# def test_finiteD_7_251_17_0__11_1_0_1_1_1_1_1_0():
#     _run_integral("finiteD_7_251_17_0__11_1_0_1_1_1_1_1_0")

@pytest.mark.intractable
def test_finiteD_7_375_13_0__7_1_1_0_1_1_1_0_1():
    _run_integral("finiteD_7_375_13_0__7_1_1_0_1_1_1_0_1")

# def test_finiteD_7_375_14_0__8_1_1_0_1_1_1_0_1():
#     _run_integral("finiteD_7_375_14_0__8_1_1_0_1_1_1_0_1")

# def test_finiteD_7_375_16_0__10_1_1_0_1_1_1_0_1():
#     _run_integral("finiteD_7_375_16_0__10_1_1_0_1_1_1_0_1")

# def test_finiteD_7_375_8_0__2_1_1_0_1_1_1_0_1():
#     _run_integral("finiteD_7_375_8_0__2_1_1_0_1_1_1_0_1")