function int_fun = interpolate_on_exo_states(fun,grd,grd_old)

fun_2D = reshape(fun,grd_old.n_Z,grd_old.n_Xi);

if grd_old.n_Xi > 1

    fun_interpolant = griddedInterpolant({grd_old.eps_Z,grd_old.eps_Xi},fun_2D);

    int_fun = fun_interpolant({grd.eps_Z,grd.eps_Xi});

else
    
    fun_interpolant = griddedInterpolant({grd_old.eps_Z},fun_2D);

    int_fun = fun_interpolant({grd.eps_Z});
    
end

int_fun = vec(int_fun);

int_fun = int_fun';
