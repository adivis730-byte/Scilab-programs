// parameters for problem
rho = 1;
Cp = 1;
L1 = 1.0;
L2 = 1.0;
u = 1;
v = 1;
// initial conditions and dirichlet conditions
T_wb = 1.0; // hot fluid
T_sb = 0.0; // cold fluid
T0 = 0.5;
epsilon = 0.000001;
disp(" ADVECTION SCHEME TO BE USED (1 / 2 / 3)");
printf(" 1 : First Order Upwind Scheme\n");
printf(" 2 : Second Order Upwind Scheme\n");
printf(" 3 : Quadratic Upwind Interpolation for Convective Kinetmatics\n");
scheme = input(" Enter Advection Scheme : ");

function [w]=weights(scheme, k)
    if (scheme == 1) then
        w(1) = 0;
        w(2) = 1;
        w(3) = 0;
    elseif (scheme == 2) then
        if (k == 2) then
            w(1) = 0;
            w(2) = 2;
            w(3) = -1;
        else
            w(1) = 0;
            w(2) = 3/2;
            w(3) = -1/2;
        end
    elseif (scheme == 3) then
        if (k == 2) then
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

// Grid initialization
imax = 20;
jmax = 20;
dx = L1 / (imax - 2);
dy = L2 / (jmax - 2);

// initial boundary conditions and dirichlet condition
T(2 : imax - 1, 2 : jmax - 1) = T0;
T(1, 1 : jmax) = T_wb;
T(1 : imax, 1) = T_sb;

// time step depending on scheme choice
dt = ((abs(u) / dx + (abs(v) / dy))) ^ -1;
if (scheme == 2) then
    dt = (2/3) * dt;
elseif (scheme == 3) then
    dt = (4/9) * dt;
else
end

//Mass flux
mx = rho * u;
my = rho * v;

// velocity upstream or downstream
mx_p = max(mx, 0);
mx_m = min(mx, 0);
my_p = max(my, 0);
my_m = min(my, 0);

// function for upstream and downstream interpolation about face centres
function [Tf_p, Tf_m] = Temp_f(w, T1, T2, T3, T4);
    Tf_p = w(1) * T3 + w(2) * T2 + w(3) * T1;
    Tf_m = w(1) * T2 + w(2) * T3 + w(3) * T4;    
endfunction

// time marching for explicit unsteady state
unsteadiness_nd = 1;
n = 0;
res_history = [];
while unsteadiness_nd > = epsilon
    n = n + 1;
    // Apply boundary condition for outlet dT/dx = 0, dT/dy = 0
    T(imax, 1 : jmax) = T(imax - 1, 1 : jmax);
    T(1 : imax, jmax) = T(1 : imax, jmax - 1);
    T_old = T + 0;
    
    // x direction mass flux
    for j = 2 : jmax - 1
        for i = 1 : imax - 1
            if (i == 1) | (i == imax - 1) then
                Te_p = T_old(i, j);
                Te_m = T_old(i + 1, j);
            else
                [w] = weights(scheme, i);
                [Te_p, Te_m] = Temp_f(w, T_old(i - 1, j), T_old(i, j), T_old(i + 1, j), T_old(i + 2, j));
            end
            hx_old(i, j) = Cp * (mx_p * Te_p + mx_m * Te_m);
        end
    end
    
    // y direction mass flux
    for j = 1 : jmax - 1
        for i = 2 : imax - 1
            if (j == 1) | (j == jmax - 1) then
                Tn_p = T_old(i, j);
                Tn_m = T_old(i, j + 1);
            else
                [w] = weights(scheme, j);
                [Tn_p, Tn_m] = Temp_f(w, T_old(i, j - 1), T_old(i, j), T_old(i, j + 1), T_old(i, j + 2));
            end
            hy_old(i, j) = Cp * (my_p * Tn_p + my_m * Tn_m);
        end
    end
    
    //calculate Advection using x and y mass fluxes
    for j = 2 : jmax - 1
        for i = 2 : imax - 1
            Q_advection_old(i, j) = (hx_old(i, j) - hx_old(i - 1, j)) * dy + (hy_old(i, j) - hy_old(i, j - 1)) * dx;
            T(i, j) = T_old(i, j) - (dt / (rho * Cp * dx * dy)) * Q_advection_old(i, j);
        end
    end
    unsteadiness_nd = max(abs(T - T_old))/dt;
    res_history(n) = unsteadiness_nd;
    printf(" TIME STEP NO %5d, unsteadiness_nd = %8.5e\n", n, unsteadiness_nd);
end


clf();
[rows, cols] = size(T);
x_axis = linspace(0, L1, rows);
y_axis = linspace(0, L2, cols);
contourf(x_axis, y_axis, T, 10);
colorbar(min(T), max(T));
X = linspace(0, 1, imax - 1);
Y = linspace(0, 1, jmax - 1);
[X1, Y1] = meshgrid(X, Y)
Xc(2: imax - 1) = (X(2: imax - 1) + X(1: imax - 2)) / 2.0;
Xc(1) = X(1);
Xc(imax) = X(imax - 1);
Yc(2: jmax - 1) = (Y(2: jmax - 1) + Y(1: jmax - 2)) / 2.0;
Yc(1) = Y(1);
Yc(jmax) = Y(jmax - 1);
[x2, y2] = meshgrid(Xc, Yc)
plot(X1, Y1, 'k ');
plot(Y1, X1, 'k ');
plot(x2, y2, 'bo');
plot(y2, x2, 'bo '); 
a = gca();
a.tight_limits = "on"; 
a.isoview = "on";      
xtitle("Temperature Distribution", "X (m)", "Y (m)");

scf(2); // Open a new window for the residual plot
clf();
plot(res_history, "b-o");

// Format the plot for better readability
a = gca();
a.log_flags = "nnn"; // Logarithmic scale for the Y-axis (Residuals)
xgrid();
xtitle("Convergence History", "Iteration (n)", "Residual (unsteadiness_nd)");

// --- Vertical Centerline Comparison ---
scf(3); // New window
clf();

// 1. Extract Simulation Data at the horizontal midpoint
mid_i = round(imax / 2); 
T_mid_sim = T(mid_i, :);
y_coords = linspace(0, L2, jmax);

// 2. Calculate Analytical Solution for x = L1/2
// Since u=v=1, the step change occurs exactly at y = x
x_mid = L1 / 2;
T_analytical = zeros(1, jmax);
for j = 1:jmax
    curr_y = y_coords(j);
    if curr_y > x_mid then
        T_analytical(j) = T_wb;
    elseif curr_y < x_mid then
        T_analytical(j) = T_sb;
    else
        T_analytical(j) = (T_wb + T_sb) / 2; // Midpoint of step
    end
end

// 3. Plotting
plot(y_coords, T_mid_sim, 'r-', 'LineWidth', 2); // Simulation
plot(y_coords, T_analytical, 'b-', 'LineWidth', 2); // Analytical

hl = legend(['Simulation (Scheme ' + string(scheme) + ')'; 'Analytical Solution']);
xtitle("Vertical Centerline Temperature Profile (at x = " + string(x_mid) + ")", ..
       "Vertical Position Y (m)", "Temperature");
xgrid();

// --- Analytical Contour Generation (Method of Characteristics) ---
scf(4); // Open a new window for Analytical Contour
clf();

// 1. Create a fine mesh for a smooth analytical look
x_an = linspace(0, L1, 100); 
y_an = linspace(0, L2, 100);
[X_an, Y_an] = meshgrid(x_an, y_an);
T_an = zeros(100, 100);

// 2. Apply MOC: Property remains constant along characteristics
// For u=1, v=1, the interface is the diagonal y = x
for i = 1:100
    for j = 1:100
        if y_an(j) > x_an(i) then
            T_an(j, i) = T_wb; // Region dominated by West Wall
        else
            T_an(j, i) = T_sb; // Region dominated by South Wall
        end
    end
end

// 3. Plotting the Analytical Result
contourf(x_an, y_an, T_an, 2);
colorbar();
a = gca();
a.isoview = "on";
xtitle("Analytical Temperature Contour (Method of Characteristics)", "X (m)", "Y (m)");

// --- UNIFIED SCHEME COMPARISON (VERTICAL CENTERLINE) ---
scf(5); clf();
mid_i = round(imax / 2); 
y_coords = linspace(0, L2, jmax);
x_mid = L1 / 2;

// 1. Analytical Solution (Step function for u=v=1)
T_analytical = zeros(1, jmax);
for j = 1:jmax
    if y_coords(j) > x_mid then
        T_analytical(j) = T_wb;
    else
        T_analytical(j) = T_sb;
    end
end

// --- UNIFIED SCHEME COMPARISON ---
scf(10); clf(); // Use a dedicated window number
mid_i = round(imax / 2);
y_v = linspace(0, L2, jmax);

// Plot Analytical First (Black Dashed)
plot(y_v, T_analytical, 'k--', 'LineWidth', 2); 

// Plot Scheme 1 if it exists
if exists("T1") then plot(y_v, T1, 'r-'); end
// Plot Scheme 2 if it exists
if exists("T2") then plot(y_v, T2, 'g-'); end
// Plot Scheme 3 if it exists
if exists("T3") then plot(y_v, T3, 'm-'); end

// If you just want to plot the CURRENT run against analytical:
plot(y_v, T(mid_i, :), 'b-o'); 

hl = legend(['Analytical'; 'Scheme 1 (Upwind)'; 'Scheme 2 (SOU)'; 'Scheme 3 (QUICK)'; 'Current Run']);
xtitle("Comparison of Advection Schemes at X = 0.5", "Y Position (m)", "Temperature");
xgrid();
