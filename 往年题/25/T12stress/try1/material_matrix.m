function D = material_matrix(E, nu)
    fac = E / ((1+nu)*(1-2*nu));
    D = fac * [1-nu, nu, 0;
               nu, 1-nu, 0;
               0, 0, (1-2*nu)/2];
end