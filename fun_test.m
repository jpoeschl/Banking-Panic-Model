handle = @(x,a,b) normcdf(1-x,a,b);

x_space = linspace(0.9,1.1,1000);

a = 2e-2;
b = 1e-2;

f1 = handle(x_space,a,b);

b = 1e-3;

f2 = handle(x_space,a,b);

b = 1e-4;

f3 = handle(x_space,a,b);

plot(x_space,f1)
hold
plot(x_space,f2)
plot(x_space,f3)