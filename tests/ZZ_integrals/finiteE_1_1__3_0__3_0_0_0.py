
#! /usr/bin/env python
from pySecDec.loop_integral import loop_package
import pySecDec as psd
import os

intname='finiteE_1_1__3_0__3_0_0_0'
templist = list(filter(None,intname.split('_')))
print(templist)

proplist = templist[5:]
proplist = [eval(x) for x in proplist]
sumexp = sum(proplist)
print(proplist)
print(sumexp)
#if os.path.isdir(tempname) == True :
#	continue
tempname = intname.replace('-','m')
print(tempname)	

if 'diminc2' in tempname :
	tempdim = '6-2*eps'
elif 'diminc4' in tempname :
	tempdim = '8-2*eps'
elif 'diminc6' in tempname :
	tempdim = '10-2*eps'
elif 'diminc8' in tempname :
	tempdim = '12-2*eps'
elif 'diminc10' in tempname :
	tempdim = '14-2*eps'
elif 'diminc12' in tempname :
	tempdim = '16-2*eps'
elif 'diminc14' in tempname :
	tempdim = '18-2*eps'
elif 'diminc16' in tempname :
	tempdim = '20-2*eps'
elif 'diminc18' in tempname :
	tempdim = '22-2*eps'
elif 'dimdec2' in tempname :
	tempdim = '2-2*eps'
else :
	tempdim = '4-2*eps'
print(tempdim)
prefstr = 'pref**('+tempdim+'-'+str(sumexp)+')'
print(prefstr)

if 'finiteE' in intname :
        # Family finteE
        famprops = ['k1**2-mt2','(k1+p1)**2-mt2','(k1+p1+p2)**2-mt2','(k1+p1+p2-p3)**2-mt2']
elif 'finiteEx12' in intname :
        # Family finiteEx12
        famprops = ['k1**2-mt2','(k1+p2)**2-mt2','(k1+p1+p2)**2-mt2','(k1+p1+p2-p3)**2-mt2']
elif 'finiteF' in intname :
        # Family finiteF
        famprops = ['k1**2-mt2','(k1+p1)**2-mt2','(k1+p1-p3)**2-mt2','(k1+p1+p2-p3)**2-mt2']
elif 'finiteFx12' in intname :
        # Family finiteFx12
        famprops = ['k1**2-mt2','(k1+p2)**2-mt2','(k1+p2-p3)**2-mt2','(k1+p1+p2-p3)**2-mt2']

li = psd.loop_integral.LoopIntegralFromPropagators(
loop_momenta = ['k1'],
external_momenta = ['p1','p2','p3'],
propagators = famprops,
powerlist = proplist,

replacement_rules = [
                        ('p1*p1', 0),
                        ('p1*p2', 's/2'),
                        ('p1*p3', 'mz2/2-t/2'),
                        ('p2*p2', 0),
                        ('p2*p3', 's/2+t/2-mz2/2'),
                        ('p3*p3', 'mz2'),
                    ],
regulator = 'eps',
dimensionality = tempdim
)

print(li.U,'\n')
print(li.F)

loop_package(

name = intname,

loop_integral = li,

real_parameters = ['s','t','mz2','mt2'],

# prefactor
#additional_prefactor = 'pref**('+str(tempdim-sumexp)+')',
#additional_prefactor = prefstr,

# the highest order of the final epsilon expansion --> change this value to whatever you think is appropriate
requested_order = 2,

# the optimization level to use in FORM (can be 0, 1, 2, 3)
form_optimization_level = 3,

# the WorkSpace parameter for FORM
form_work_space = '500M',

# the method to be used for the sector decomposition
# valid values are ``iterative`` or ``geometric`` or ``geometric_ku``
decomposition_method = 'iterative',
#decomposition_method = 'geometric',
# if you choose ``geometric[_ku]`` and 'normaliz' is not in your
# $PATH, you can set the path to the 'normaliz' command-line
# executable here
#normaliz_executable='/path/to/normaliz',

# whether or not to produce code to perform the contour deformation
# contour deformation is not required if we only want to compute euclidean points (all Mandelstam invariants negative)
contour_deformation = True,
	
# no symmetries --> no need to run the full symmetry finder
#use_dreadnaut = True,

)

