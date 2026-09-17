from pySecDec.algebra import Polynomial,ExponentiatedPolynomial
from .return_arguments import *

U = ExponentiatedPolynomial(expolist=[[1,0,1,0,0,0,0,0,0], [1,0,0,1,0,0,0,0,0], [1,0,0,0,1,0,0,0,0], [1,0,0,0,0,1,0,0,0], [0,1,1,0,0,0,0,0,0], [0,1,0,1,0,0,0,0,0], [0,1,0,0,1,0,0,0,0], [0,1,0,0,0,1,0,0,0], [0,0,1,0,1,0,0,0,0], [0,0,1,0,0,1,0,0,0], [0,0,0,1,1,0,0,0,0], [0,0,0,1,0,1,0,0,0]], coeffs=['1', '1', '1', '1', '1', '1', '1', '1', '1', '1', '1', '1'], polysymbols=['x2','x3','x4','x6','x7','x8','eps','U','F'], exponent='-2 + 3*eps')

F = ExponentiatedPolynomial(expolist=[[2,0,1,0,0,0,0,0,0], [2,0,0,1,0,0,0,0,0], [2,0,0,0,1,0,0,0,0], [2,0,0,0,0,1,0,0,0], [1,1,1,0,0,0,0,0,0], [1,1,0,1,0,0,0,0,0], [1,1,0,0,1,0,0,0,0], [1,1,0,0,0,1,0,0,0], [1,0,2,0,0,0,0,0,0], [1,0,1,1,0,0,0,0,0], [1,0,1,0,1,0,0,0,0], [1,0,1,0,0,1,0,0,0], [1,0,0,2,0,0,0,0,0], [1,0,0,1,1,0,0,0,0], [1,0,0,1,0,1,0,0,0], [0,2,1,0,0,0,0,0,0], [0,2,0,1,0,0,0,0,0], [0,2,0,0,1,0,0,0,0], [0,2,0,0,0,1,0,0,0], [0,1,2,0,0,0,0,0,0], [0,1,1,1,0,0,0,0,0], [0,1,1,0,1,0,0,0,0], [0,1,1,0,0,1,0,0,0], [0,1,0,2,0,0,0,0,0], [0,1,0,1,1,0,0,0,0], [0,1,0,1,0,1,0,0,0], [0,0,2,0,1,0,0,0,0], [0,0,2,0,0,1,0,0,0], [0,0,1,1,1,0,0,0,0], [0,0,1,1,0,1,0,0,0], [0,0,0,2,1,0,0,0,0], [0,0,0,2,0,1,0,0,0]], coeffs=['mt2', 'mt2', 'mt2', 'mt2', '2*mt2', '2*mt2', '2*mt2', '2*mt2', 'mt2', '2*mt2 - mz2', '2*mt2 - 2*mz2 + s + t', '2*mt2 - mz2', 'mt2', '2*mt2', '2*mt2 - s', 'mt2', 'mt2', 'mt2', 'mt2', 'mt2', '2*mt2 - mz2', '2*mt2 - mz2', '2*mt2 - t', 'mt2', '2*mt2', '2*mt2', 'mt2', 'mt2', '2*mt2 - mz2', '2*mt2 - mz2', 'mt2', 'mt2'], polysymbols=['x2','x3','x4','x6','x7','x8','eps','U','F'], exponent='-2 - 2*eps')

p = Polynomial(expolist=[[1,0,1,0,0,0,1,1,0], [1,0,1,0,0,0,0,1,0], [1,0,0,1,0,0,1,1,0], [1,0,0,1,0,0,0,1,0], [0,1,1,0,0,0,1,1,0], [0,1,1,0,0,0,0,1,0]], coeffs=['2*mz2^2 + 4*mz2*s - 2*s^2 - 4*mz2*t + 2*t^2', 'mz2^2 + 2*mz2*s - s^2 - 2*mz2*t + t^2', '2*mz2*s - 2*s^2 - 2*s*t', 'mz2*s - s^2 - s*t', '2*mz2^2 + 2*mz2*s - 4*mz2*t + 2*s*t + 2*t^2', 'mz2^2 + mz2*s - 2*mz2*t + s*t + t^2'], polysymbols=['x2','x3','x4','x6','x7','x8','eps','U','F'])

finiteCx12_6_476_7_0__0_0_2_1_1_0_1_1_1 = return_arguments(

name = 'finiteCx12_6_476_7_0__0_0_2_1_1_0_1_1_1',
integration_variables = ['x2','x3','x4','x6','x7','x8'],
regulators = ['eps'],
real_parameters = ['s','t','mz2','mt2'],
form_optimization_level = 3,
form_work_space = '4G',
requested_orders = [1],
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
