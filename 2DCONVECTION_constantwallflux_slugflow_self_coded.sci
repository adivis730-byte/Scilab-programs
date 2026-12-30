// Program paramters
rho = 1;
Cp = 1;
u = 1;
v = 0;
Re = 100;
Pr = 0.7
k = 1 / (Re * Pr);

// Initial Boundary conditions
T0 = 0.0;
T_wb = 1.0;
flux_nb = 0.01;
flux_sb = 0.5;
//Grid Generation
imax = 42;
jmax = 10;
L1 = 20.0;
L2 = 1.0;
dx = L1 / (imax - 2);
dy = L2 / (jmax - 2);

// Input for scheme
disp(" ADVECTION SCHEME TO BE USED (1 / 2 / 3)");
printf(" 1 : First Order Upwind Scheme\n");
printf(" 2 : Second Order Upwind Scheme\n");
printf(" 3 : Quadratic Upwind Interpolation for Convective Kinetmatics\n");
scheme = input(" Enter Advection Scheme : ");

// Weights function for the schemes and
function [w] = weights(scheme, k)
    if (scheme == 1) then
        w(1) = 0;
        w(2) = 1;
        w(3) = 0;
    elseif (scheme == 2) then
        if (k == 2) then // for boundary due to need for two upstream cells
            w(1) = 0;
            w(2) = 2;
            w(3) = -1;
        else
            w(1) = 0;
            w(2) = 3/2;
            w(3) = -1/2;
        end
    elseif (scheme == 3) then
        if (k == 2) then // for boundary due to need for two upstream and one downstream cells
            w(1) = 1/3;
            w(2) = 1;
            w(3) = -1/3;
        else
            w(1) = 3/8;
            w(2) = 6/8;
            w(3) = -1/8;
        end
    end // This end properly closes the 'if scheme' block
endfunction // This endfunction properly closes the function


// Time step for Implicit method for each scheme
t1 = (abs(u) / dx) + (abs(v) / dy);
alpha = k / (rho * Cp);
t2 = 2 * alpha * (1 / (dx^2) + 1 / (dy^2));
if (scheme == 1) then
    dt = (t1 + t2)^(-1)
elseif (scheme == 2) then
    dt = ((3 / 2) * t1 + t2)^(-1);
else
    dt = ((9 / 4) * t1 + t2)^(-1);
end

// Initial conditions and Dirichlet Conditions
// inlet and wall conditions
T(1, 1 : jmax) = T_wb;

// Initial conditions
T(2 : imax - 1, 2 : jmax - 1) = T0;

// Mass flux
mx = rho * u;
my = rho * v;

//direction of velocity based mass flowrate
mx_p = max(mx, 0); 
mx_m = min(mx, 0);
my_p = max(my, 0);
my_m = min(my, 0);

//Function for interpolation between 4 adjacent cells depending on velocity direction
function [T_p, T_m] = Temp(w, T1, T2, T3, T4);
    T_p = w(1) * T3 + w(2) * T2 + w(3) * T1;
    T_m = w(1) * T2 + w(2) * T3 + w(3) * T4;    
endfunction

// Time - Marching
unsteadiness_nd = 1;
n = 0;
epsilon = 0.0001;

while unsteadiness_nd >= epsilon
    n = n + 1;
    // Non - Dirichlet condition for Outlet  // Non - Dirichlet condition for Constant wall flux
    T(imax, 1 : jmax) = T(imax - 1, 1 : jmax);
    T(1 : imax, jmax) = T(1 : imax, jmax - 1) + (flux_nb * dy) / (2 * k);
    T(1 : imax, 1) = T(1 : imax, 2) + (flux_sb * dy) / (2 * k);
    
    //old temperature is new temeperature for next iteration
    T_old = T;
    
    // conduction x direction
    for j = 2 : jmax -1;
        for i = 1 : imax -1;
            if (i == 1) | (i == imax - 1) then // Boundary is half cell
                qx_old(i, j) = -k * (T_old(i +1, j) - T_old(i, j)) / (dx / 2.0);
            else
                qx_old(i, j) = -k * (T_old(i +1, j) - T_old(i, j)) / dx;
            end
        end
    end
    
    //conduction y direction
    for j = 1 : jmax - 1
        for i = 2 : imax - 1
            if (j == 1) | (j == jmax - 1) then // Boundary is half cells
                qy_old(i, j) = - k * (T_old(i, j + 1) - T_old(i, j)) / (dy / 2.0);
            else
                qy_old(i, j) = -k * (T_old(i, j + 1) - T_old(i, j)) / dy;
            end
        end
    end
    
    // Advection x direction
    for j = 2 : jmax - 1
        for i = 1 : imax - 1
            if( i == 1) | (i == imax - 1) then // First order Upwind for boundary cells
                Tx_p = T_old(i, j);
                Tx_m = T_old(i + 1, j);
            else // Interior Any scheme is posisble
                [w] = weights(scheme, i);
                [Tx_p, Tx_m] = Temp(w, T_old(i - 1, j), T_old(i, j), T_old(i + 1, j), T_old(i + 2, j));
            end
            hx_old(i, j) = Cp * (mx_p * Tx_p + mx_m * Tx_m);
        end
    end
    
    // Advection y direction
    for j = 1 : jmax - 1
        for i = 2 : imax - 1
            if( j == 1) | (j == jmax - 1) then // First order Upwind for boundary cells
                Ty_p = T_old(i, j);
                Ty_m = T_old(i, j + 1);
            else // Interior Any scheme is posisble
                [w] = weights(scheme, j);
                [Ty_p, Ty_m] = Temp(w, T_old(i, j - 1), T_old(i, j), T_old(i, j + 1), T_old(i, j + 2));
            end
            hy_old(i, j) = Cp * (my_p * Ty_p + my_m * Ty_m);
        end
    end
    
    // Solve for convection
    for i = 2 : imax - 1
        for j = 2 : jmax - 1
            Q_advection_old(i, j) = (hx_old(i, j) - hx_old(i - 1, j)) * dy + (hy_old(i, j) - hy_old(i, j - 1)) * dx;
            Q_conduction_old(i, j) = (qx_old(i - 1, j) - qx_old(i, j)) * dy + (qy_old(i, j - 1) - qy_old(i, j)) * dx;
            Q_convection_old(i, j) =  - Q_advection_old(i, j) + Q_conduction_old(i, j);
            T(i, j) = T_old(i, j) + (dt / (rho * Cp * dx * dy)) * Q_convection_old(i, j);
        end
    end
    unsteadiness_nd = max(abs(T - T_old))/dt;
    printf(" TIME STEP NO %5d, unsteadiness_nd = %8.5e\n", n, unsteadiness_nd);
end

//Plot Contour
clf();
[rows, cols] = size(T);
x_axis = linspace(0, L1, rows);
y_axis = linspace(0, L2, cols);
[X, Y] = meshgrid(x_axis, y_axis);
contourf(x_axis, y_axis, T, 10);
colorbar(min(T), max(T));
xtitle("Temperature Distribution", "X (m)", "Y (m)");
