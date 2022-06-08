
x0 = [-0.789953267934687; 0.389584539010762; 0.090483192472195; 0.1];

options = optimset('Display','iter','MaxIter',1e4,'MaxFunEvals',1e4);

[x1,fval] = fminsearch(@calibration_1,x0,options);
[x1,fval] = fminsearch(@calibration_1,x1,options);
disp(x1)

disp(fval)