"""Read an msolve parametrization and print the eliminating polynomial's degree and size."""
import sys, ast
t = open(sys.argv[1]).read().strip().rstrip(':')
d = ast.literal_eval(t)
par = d[1]
deg, coeffs = par[5][1][0]
print('unknowns', par[1], 'solutions', par[2], 'linear form', par[4])
print('eliminating polynomial: degree', deg, 'largest coefficient digits', max(len(str(abs(c))) for c in coeffs))
