from pySecDec.algebra import Polynomial,ExponentiatedPolynomial
from .return_arguments import *

U = ExponentiatedPolynomial(expolist=[[1,0,1,0,0,0,0,0], [1,0,0,1,0,0,0,0], [1,0,0,0,1,0,0,0], [0,1,1,0,0,0,0,0], [0,1,0,1,0,0,0,0], [0,1,0,0,1,0,0,0], [0,0,1,0,1,0,0,0], [0,0,0,1,1,0,0,0]], coeffs=['1', '1', '1', '1', '1', '1', '1', '1'], polysymbols=['x0','x1','x4','x6','x8','eps','U','F'], exponent='-2 + 3*eps')

F = ExponentiatedPolynomial(expolist=[[1,0,2,0,0,0,0,0], [1,0,1,1,0,0,0,0], [1,0,1,0,1,0,0,0], [1,0,0,2,0,0,0,0], [1,0,0,1,1,0,0,0], [1,0,0,0,2,0,0,0], [0,1,2,0,0,0,0,0], [0,1,1,1,0,0,0,0], [0,1,1,0,1,0,0,0], [0,1,0,2,0,0,0,0], [0,1,0,1,1,0,0,0], [0,1,0,0,2,0,0,0], [0,0,2,0,1,0,0,0], [0,0,1,1,1,0,0,0], [0,0,1,0,2,0,0,0], [0,0,0,2,1,0,0,0], [0,0,0,1,2,0,0,0]], coeffs=['mt2', '2*mt2 - mz2', '2*mt2 - mz2', 'mt2', '2*mt2 - s', 'mt2', 'mt2', '2*mt2 - mz2', '2*mt2 - 2*mz2 + s + t', 'mt2', '2*mt2', 'mt2', 'mt2', '2*mt2 - mz2', 'mt2', 'mt2', 'mt2'], polysymbols=['x0','x1','x4','x6','x8','eps','U','F'], exponent='-2 - 2*eps')

p = Polynomial(expolist=[[0,0,2,0,1,1,1,0], [0,0,2,0,1,0,1,0], [0,0,1,1,1,1,1,0], [0,0,1,1,1,0,1,0], [0,0,1,0,2,1,1,0], [0,0,1,0,2,0,1,0], [0,0,1,0,1,1,0,1], [0,0,1,0,1,0,0,1], [0,0,0,2,1,1,1,0], [0,0,0,2,1,0,1,0], [0,0,0,1,2,1,1,0], [0,0,0,1,2,0,1,0], [0,0,0,1,1,1,0,1], [0,0,0,1,1,0,0,1], [0,0,0,0,3,1,1,0], [0,0,0,0,3,0,1,0], [0,0,0,0,2,1,0,1], [0,0,0,0,2,0,0,1]], coeffs=['-4*mt2^2*mz2 + 4*mt2^2*t', '-2*mt2^2*mz2 + 2*mt2^2*t', '-8*mt2^2*mz2 + 4*mt2*mz2^2 + 8*mt2^2*t - 4*mt2*mz2*t', '-4*mt2^2*mz2 + 2*mt2*mz2^2 + 4*mt2^2*t - 2*mt2*mz2*t', '-8*mt2^2*mz2 + 4*mt2*mz2^2 - 20*mt2*mz2*s + 12*mz2^2*s + 8*mt2*s^2 - 10*mz2*s^2 + 2*s^3 + 8*mt2^2*t - 4*mt2*mz2*t + 8*mt2*s*t - 10*mz2*s*t + 4*s^2*t + 2*s*t^2', '-4*mt2^2*mz2 + 2*mt2*mz2^2 - 10*mt2*mz2*s + 6*mz2^2*s + 4*mt2*s^2 - 5*mz2*s^2 + s^3 + 4*mt2^2*t - 2*mt2*mz2*t + 4*mt2*s*t - 5*mz2*s*t + 2*s^2*t + s*t^2', '6*mt2*mz2 - 6*mt2*t', '-2*mt2*mz2 + 2*mt2*t', '-4*mt2^2*mz2 + 4*mt2^2*t', '-2*mt2^2*mz2 + 2*mt2^2*t', '-8*mt2^2*mz2 - 12*mt2*mz2*s + 8*mt2*s^2 + 4*mz2*s^2 - 2*s^3 + 8*mt2^2*t + 8*mt2*s*t - 2*s^2*t', '-4*mt2^2*mz2 - 6*mt2*mz2*s + 4*mt2*s^2 + 2*mz2*s^2 - s^3 + 4*mt2^2*t + 4*mt2*s*t - s^2*t', '6*mt2*mz2 - 6*mt2*t', '-2*mt2*mz2 + 2*mt2*t', '-4*mt2^2*mz2 - 8*mt2*mz2*s + 4*mt2*s^2 + 4*mt2^2*t + 4*mt2*s*t', '-2*mt2^2*mz2 - 4*mt2*mz2*s + 2*mt2*s^2 + 2*mt2^2*t + 2*mt2*s*t', '6*mt2*mz2 + 12*mz2*s - 6*s^2 - 6*mt2*t - 6*s*t', '-2*mt2*mz2 - 4*mz2*s + 2*s^2 + 2*mt2*t + 2*s*t'], polysymbols=['x0','x1','x4','x6','x8','eps','U','F'])

finiteBx12_5_339_8_0__4_1_0_0_1_0_1_0_1 = return_arguments(

name = 'finiteBx12_5_339_8_0__4_1_0_0_1_0_1_0_1',
integration_variables = ['x0','x1','x4','x6','x8'],
regulators = ['eps'],
real_parameters = ['s','t','mz2','mt2'],
form_optimization_level = 3,
form_work_space = '4G',
requested_orders = [2],
polynomials_to_decompose = [U,F],
polynomial_names = ['U','F'],
other_polynomials = [p],
decomposition_method = 'iterative',
#use_dreadnaut=True,
#use_Pak = False,
#use_light_Pak = False,
#use_iterative_sort = False,
#contour_deformation_polynomial = 'F',
positive_polynomials = ['U','F'],
prefactor = 'gamma(1 + 2*eps)',

)
