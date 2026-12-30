// Non uniform Grid
L1 = 1; L2 = 1; imax = 15; jmax = 15;

// parameters for problem
rho = 1; Cp = 1; u = -1; v = -1;
T0 = 0.5; T_eb = 1.0; T_nb = 0.0; dt = 100000;

// Robert's inflation
beta = 1.2; 
beta_1 = beta + 1;
beta_2 = beta - 1;
zeta = linspace(0, 1, imax - 1);
ratio = (beta_1 / beta_2) ^ (2 * zeta - 1);
numerator = (beta_1 * ratio - beta_2);
denominator = 2 * (1 + ratio);
x = L1 * numerator ./ denominator;
y = x;

// Cell centers
xc = zeros(1, imax);
xc(2: imax - 1) = (x(2: imax - 1) + x(1: imax - 2)) / 2.0;
xc(1) = x(1); xc(imax) = x(imax - 1);
yc = xc;
[Xc, Yc] = meshgrid(xc, yc);

// Spacing (Initializing to avoid Invalid Index errors)
dx = zeros(imax, 1);
dx(2: imax - 1) = (x(2: imax - 1) - x(1: imax - 2))';
dy = dx;

// Pre-allocate Weight Matrices
we_p = zeros(imax, 3); we_m = zeros(imax, 3);
wn_p = zeros(jmax, 3); wn_m = zeros(jmax, 3);

disp(" ADVECTION SCHEME TO BE USED (1 / 2 / 3)");
printf(" 1 : First Order Upwind Scheme\n");
printf(" 2 : Second Order Upwind Scheme\n");
printf(" 3 : Quadratic Upwind Interpolation\n");
scheme = input(" Enter Advection Scheme : ");

function [w] = weights(scheme, Ds_D, Ds_U, Ds_UU)
    if (scheme == 1) then 
        w(1) = 0; w(2) = 1; w(3) = 0;
    elseif (scheme == 2) then 
        w(1) = 0;
        w(2) = (2 * Ds_U + Ds_UU) / (Ds_U + Ds_UU);
        w(3) = - Ds_U / (Ds_U + Ds_UU);
    elseif (scheme == 3) then
        w(1) = (Ds_U * (2 * Ds_U + Ds_UU)) / ((Ds_D + 2 * Ds_U + Ds_UU) * (Ds_U + Ds_D));
        w(2) = (Ds_D * (2 * Ds_U + Ds_UU)) / ((Ds_D + Ds_U) * (Ds_U + Ds_UU));
        w(3) = - Ds_D * Ds_U / ((Ds_U + Ds_UU) * (Ds_D + 2 * Ds_U + Ds_UU));
    end
endfunction

// Calculate weights
for i = 2 : imax - 2
    [we] = weights(scheme, dx(i+1), dx(i), dx(i-1));
    we_p(i, 1:3) = we';
    [we] = weights(scheme, dx(i), dx(i+1), dx(i+2));
    we_m(i, 1:3) = we';
end
for j = 2 : jmax - 2
    [wn] = weights(scheme, dy(j+1), dy(j), dy(j-1));
    wn_p(j, 1:3) = wn'; // Note index (j, 1:3) to match imax logic
    [wn] = weights(scheme, dy(j), dy(j+1), dy(j+2));
    wn_m(j, 1:3) = wn';
end

// Pre-allocate and IC/BCs
T = zeros(imax, jmax);
T(2 : imax - 1, 2 : jmax - 1) = T0;
T(1 : imax, jmax) = T_nb;
T(imax, 1 : jmax) = T_eb;

mx = rho * u; my = rho * v;
mx_p = max(mx, 0); mx_m = min(mx, 0);
my_p = max(my, 0); my_m = min(my, 0);

aE = zeros(imax, jmax); aN = zeros(imax, jmax);
aP0 = zeros(imax, jmax); aP = zeros(imax, jmax);

for j = 2 : jmax - 1
    for i = 1 : imax - 1
        aE(i,j) = - mx_m * dy(j);
    end
end
for j = 1 : jmax - 1
    for i = 2: imax - 1
        aN(i, j) = - my_m * dx(i);
    end
end
for j = 2: jmax - 1
    for i = 2: imax - 1
        aP0(i, j) = rho * dx(i) * dy(j) / dt;
        aP(i, j) = aP0(i, j) + aE(i-1, j) + aE(i, j) + aN(i, j-1) + aN(i, j);
        aP(i, j) = aP(i, j) + mx * dy(j) + my * dx(i);
    end
end

function [Tfd1, Tfd2] = Temp_f_d(k, wf_p, wf_m, T1, T2, T3, T4)
    Tfd1 = wf_p(k, 1) * T3 + (wf_p(k, 2) - 1) * T2 + wf_p(k, 3) * T1;
    Tfd2 = wf_m(k, 1) * T2 + (wf_m(k, 2) - 1) * T3 + wf_m(k, 3) * T4;
endfunction

// Face temp storage
Ted_p = zeros(imax, jmax); Ted_m = zeros(imax, jmax);
Tnd_p = zeros(imax, jmax); Tnd_m = zeros(imax, jmax);

unsteadiness_nd = 1; n = 0; epsilon_t = 0.0001;
T_old = T;

while unsteadiness_nd >= epsilon_t
    n = n + 1;
    T(1:imax, 1) = T(1:imax, 2); 
    T(1, 1:jmax) = T(2, 1:jmax); 
    T_old = T;
    
    Error = 1; N = 0; epsilon_innerGS = 0.0001;
    while Error >= epsilon_innerGS
        T(1:imax, 1) = T(1:imax, 2);
        T(1, 1:jmax) = T(2, 1:jmax);
        T_old_iter_inner = T;
        N = N + 1;
        
        for j = 2 : jmax - 1
            for i = 1 : imax - 1
                if (i == 1) | (i == imax - 1) then
                    Ted_p(i, j) = 0; Ted_m(i, j) = 0;
                else
                    [Tedp, Tedm] = Temp_f_d(i, we_p, we_m, T_old_iter_inner(i-1, j), T_old_iter_inner(i, j), T_old_iter_inner(i+1, j), T_old_iter_inner(i+2, j));
                    Ted_p(i, j) = Tedp; Ted_m(i, j) = Tedm;
                end
            end
        end
        
        for j = 1 : jmax - 1
            for i = 2 : imax - 1
                if (j == 1) | (j == jmax - 1) then
                    Tnd_p(i, j) = 0; Tnd_m(i, j) = 0;
                else
                    [Tndp, Tndm] = Temp_f_d(j, wn_p, wn_m, T_old_iter_inner(i, j-1), T_old_iter_inner(i, j), T_old_iter_inner(i, j+1), T_old_iter_inner(i, j+2));
                    Tnd_p(i, j) = Tndp; Tnd_m(i, j) = Tndm;
                end
            end
        end
        
        for j = jmax - 1 : -1 : 2
            for i = imax - 1 : -1 : 2
                Q_adv = (mx_p * Ted_p(i, j) + mx_m * Ted_m(i, j)) * dy(j) - (mx_p * Ted_p(i-1, j) + mx_m * Ted_m(i-1, j)) * dy(j);
                Q_adv = Q_adv + (my_p * Tnd_p(i, j) + my_m * Tnd_m(i, j)) * dx(i) - (my_p * Tnd_p(i, j-1) + my_m * Tnd_m(i, j-1)) * dx(i);
                
                b = aP0(i, j) * T_old(i, j) - Q_adv;
                T(i, j) = (aE(i, j) * T(i+1, j) + (aE(i-1, j) + mx * dy(j)) * T(i-1, j) + aN(i, j) * T(i, j+1) + (aN(i, j-1) + my * dx(i)) * T(i, j-1) + b) / aP(i, j);
            end
        end
        Error = max(abs(T - T_old_iter_inner));
    end
    unsteadiness_nd = max(abs(T - T_old)) / dt;
    printf(" TIME STEP %d, Unsteadiness = %e\n", n, unsteadiness_nd);
end

// Plotting
clf();
[rows, cols] = size(T);
x_axis = linspace(0, L1, rows);
y_axis = linspace(0, L2, cols);
[X, Y] = meshgrid(x_axis, y_axis);
contourf(x_axis, y_axis, T, 10);
colorbar(min(T), max(T));
plot(X, Y, 'k ');
plot(Y, X ,'k');

