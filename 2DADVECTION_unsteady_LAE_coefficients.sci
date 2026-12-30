// Non unifrom Grid
L1 = 1;
L2 = 1;
imax = 20;
jmax = 20;

// parameters for problem
rho = 1;
Cp = 1;
u = -1;
v = -1;
T0 = 0.5;
T_eb = 1.0;
T_nb = 0.0;
dt = 1000;

// Robert's inflation
beta = 1.2; // stretching factor
beta_1 = beta + 1;
beta_2 = beta - 1;
zeta = linspace(0, 1, imax -1);
ratio = (beta_1 /beta_2) ^ (2 * zeta - 1);
numerator = (beta_1 * ratio -beta_2);
denominator = 2 * (1 + ratio);
x = L1 * numerator ./ denominator;
y = x;
xc = zeros(1, imax);
xc(2: imax - 1) = (x(2: imax - 1) + x(1: imax - 2)) / 2.0;
xc(1) = x(1);
xc(imax) = x(imax - 1);
yc = xc;
[Xc, Yc] = meshgrid(xc, yc);
Zc = zeros(jmax, imax);
[X, Y] = meshgrid(x, y);
Z = zeros(jmax, imax);
dx = zeros(imax, 1);
dx(2: imax - 1) = (x(2: imax - 1) - x(1: imax - 2))';
dy = dx;
dcx = zeros(1, imax-1);
dcx(1 : imax - 1) = xc(2 : imax) - xc(1 : imax - 1);
dcy = dcx;

disp(" ADVECTION SCHEME TO BE USED (1 / 2 / 3)");
printf(" 1 : First Order Upwind Scheme\n");
printf(" 2 : Second Order Upwind Scheme\n");
printf(" 3 : Quadratic Upwind Interpolation for Convective Kinetmatics\n");
scheme = input(" Enter Advection Scheme : ");

function [w] = weights(scheme, Ds_D, Ds_U, Ds_UU)
    if (scheme == 1) then // First Order Upwind Scheme
        w(1) = 0;
        w(2) = 1;
        w(3) = 0;
    elseif (scheme == 2) then // Second Order Upwind Scheme
        w(1) = 0;
        w(2) = (2 *Ds_U + Ds_UU) / (Ds_U + Ds_UU);
        w(3) = - Ds_U / (Ds_U + Ds_UU);
    elseif (scheme == 3) then
        w(1) = (Ds_U * (2 * Ds_U + Ds_UU)) / ((Ds_D + 2 * Ds_U + Ds_UU) * (Ds_U + Ds_D));
        w(2) = (Ds_D * (2 * Ds_U + Ds_UU)) / ((Ds_D + Ds_U) * (Ds_U + Ds_UU));
        w(3) = - Ds_D * Ds_U / ((Ds_U + Ds_UU) * (Ds_D + 2 * Ds_U + Ds_UU));
    else
    end
endfunction

// weights for both positive and negetive direction of velocity

//East weights for non uniform grid
for i = 2 : imax - 2
    [we] = weights(scheme, dx(i + 1), dx(i), dx(i - 1));
    we_p(i, 1 : 3) = we';
    [we] = weights(scheme, dx(i), dx(i + 1), dx(i + 2));
    we_m(i, 1 : 3) = we';
end

//North weights for non uniform grid
for j = 2 : jmax - 2
    [wn] = weights(scheme, dy(j + 1), dy(j), dy(j - 1));
    wn_p(j, 1 : 3) = wn';
    [wn] = weights(scheme, dy(j), dy(j + 1), dy(j + 2));
    wn_m(j, 1 : 3) = wn';
end

// initial Conditions and Dirichlet boundary conditions

T(2 : imax - 1, 2 : jmax - 1) = T0;
T(1 : imax, jmax) = T_nb;
T(imax, 1 : jmax) = T_eb;

//Mass Flow rates for X and Y direction
mx = rho * u;
my = rho * v;

// Mass flow rate positive and negetive direction depening on velocity
mx_p = max(mx, 0);
mx_m = min(mx, 0);
my_p = max(my, 0);
my_m = min(my, 0);

// Coefficients
aE = zeros(imax, jmax);
aN = zeros(imax, jmax);
aP0 = zeros(imax, jmax);
aP = zeros(imax, jmax);

// Coefficients aN and aE for Advection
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

// Central Coefficient aP0 ansd aP

for j = 2: jmax - 1
    for i = 2: imax - 1
        aP0(i, j) = rho * dx(i) * dy(j) / dt;  // Generation of each cell
        aP(i, j) = aP0(i, j) + aE(i - 1, j) + aE(i, j) + aN(i, j - 1) + aN(i, j) + mx * dy(j) + my * dx(i);
    end
end


// Find face centre temperatures

function [Tfd1, Tfd2] = Temp_f_d(k, wf_p, wf_m, T1, T2, T3, T4)
    Tfd1 = wf_p(k, 1) * T3 + (wf_p(k, 2) - 1) * T2 + wf_p(k, 3) * T1;
    Tfd2 = wf_m(k, 1) * T2 + (wf_m(k, 2) - 1) * T3 + wf_m(k, 3) * T4;
endfunction

// Face temp storage
Ted_p = zeros(imax, jmax); Ted_m = zeros(imax, jmax);
Tnd_p = zeros(imax, jmax); Tnd_m = zeros(imax, jmax);

// Time march with implicit method
unsteadiness_nd = 1
n = 0;
Ntot = 0;
epsilon_t = 0.0000000001;
res_history = [];

while unsteadiness_nd > = epsilon_t
    n = n + 1;
    // Non Dirichlet conditions for Outlet condition dT/dx = 0, dT/dy = 0;
    T(1 : imax, 1) = T(1 : imax, 2); //dT/dy = 0
    T(1, 1 : jmax) = T(2, 1 : jmax); //dT/dx = 0
    // Iteration by Gauss - Siedel at each time step inner loop
    T_old = T;
    
    N = 0;
    epsilon_innerGS = 0.0001;
    Error = 1;
    while Error > = epsilon_innerGS
        
        //Reapply Boudnary conditions Non - Dirichlet for each GS inner loop as well
        T(1 : imax, 1) = T(1 : imax, 2); //dT/dy = 0
        T(1, 1 : jmax) = T(2, 1 : jmax); //dT/dx = 0
        T_old_iter_inner = T;
        N = N + 1;
        
        // Temperatures at face centres for x direction
        for j = 2 : jmax - 1
            for i = 1 : imax - 1
                if ( i == 1) | (i == imax - 1) then // apply First Order Upwind scheme
                    Ted_p(i, j) = 0;
                    Ted_m(i, j) = 0;
                else
                    [Tedp, Tedm] = Temp_f_d(i, we_p, we_m, T_old_iter_inner(i - 1, j), T_old_iter_inner(i, j), T_old_iter_inner(i + 1, j), T_old_iter_inner(i + 2, j));
                    Ted_p(i, j) = Tedp;
                    Ted_m(i, j) = Tedm;
                end
            end
        end
        
        // Temperatures at face centres for y direction
        for j = 1 : jmax - 1
            for i = 2 : imax - 1
                if (j == 1) | (j == jmax - 1) then // apply First Order Upwind scheme
                    Tnd_p(i, j) = 0;
                    Tnd_m(i, j) = 0;
                else
                    [Tndp, Tndm] = Temp_f_d(j, wn_p, wn_m, T_old_iter_inner(i, j - 1), T_old_iter_inner(i, j), T_old_iter_inner(i, j + 1), T_old_iter_inner(i, j + 2));
                    Tnd_p(i, j) = Tndp;
                    Tnd_m(i, j) = Tndm;
                end
            end
        end
        
        // Advection
        for j = jmax - 1 : -1 : 2
            for i = imax - 1 : -1 : 2
                //Advection for all direction first x and then y
                Q_advection_old_iter = (mx_p * Ted_p(i, j) + mx_m * Ted_m(i, j)) * dy(j) - (mx_p * Ted_p(i - 1, j) + mx_m * Ted_m(i -1, j)) *dy(j);
                Q_advection_old_iter = Q_advection_old_iter + (my_p * Tnd_p(i, j) + my_m * Tnd_m(i, j)) * dx(i) - (my_p * Tnd_p(i, j - 1) + my_m * Tnd_m(i, j - 1)) * dx(i);
                //Source term
                b = aP0(i, j) * T_old(i, j) - Q_advection_old_iter;
                
                //Centre temp T(i, j) = (aE * TE + aW * TW + aN * TN + aS * TS + b)/ aP
                T(i, j) = aE(i, j) * T(i + 1, j) + (aE(i - 1, j) + mx * dy(j)) * T(i - 1, j) + aN(i, j) * T(i, j + 1) + (aN(i, j) + my * dx(i)) * T(i, j - 1) + b;
                T(i, j) = T(i, j) / aP(i, j);
            end
        end
        
        //Error
        Error = max(abs(T - T_old_iter_inner));
        printf(" ITERATION NUMBER %5d, Error = %8.5e\n", N, Error);
    end
    Ntot = Ntot + N;
    unsteadiness_nd = max(abs(T - T_old))/ dt;
    res_history(n) = unsteadiness_nd;
    printf(" TIME STEP NO %5d, unsteadiness_nd = %8.5e\n", n, unsteadiness_nd);
end

clf();
[rows, cols] = size(T);
x_axis = linspace(0, L1, rows);
y_axis = linspace(0, L2, cols);
contourf(x_axis, y_axis, T, 10);
colorbar(min(T), max(T));
plot(Xc,Yc, 'bo');
plot(Yc, Xc, 'bo');
plot(X, Y, 'k ');
plot(Y, X ,'k');
a = gca();
a.tight_limits = "on"; 
a.isoview = "on";      
xtitle("Temperature Distribution", "X (m)", "Y (m)");

scf(2); // Open a new window for the residual plot
clf();
plot(res_history, "b-o");

// Format the plot for better readability
a = gca();
//a.log_flags = "nln"; // Logarithmic scale for the Y-axis (Residuals)
xgrid();
xtitle("Convergence History", "Iteration (n)", "Residual (unsteadiness_nd)");




