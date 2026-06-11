function a_ii = newton_(a0)

f = @(x) x^3 -3*x^2 + 1.5*x - 1./6;
df = @(x) 3*x^2 - 6*x + 1.5;
a_ii = 0;
while 1
    a_ii = a0 - f(a0)/df(a0);
    if abs(a_ii - a0) < 1e-15
        break
    end
    a0   = a_ii;
end
    