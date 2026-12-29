from verify import *
z=integrate(3,126,352,7,72,False)
print('quarter')
F=quarter_map(z)
print('q',*[f[UNITS[0]].str(5) for f in F])
h,full=returns(F)
print('linear h',linear(h))
print('linear full',linear(full))
D,lam=normal(full)
