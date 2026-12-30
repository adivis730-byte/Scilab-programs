// Non unifrom Grid
L1 = 1;
L2 = 1;
imax = 15;
jmax = 15;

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
dx(2: imax - 1) = x(2 : imax - 1) - x(1 : imax - 2);
dcx(1 : imax - 1) = xc(2 : imax) - xc(1 : imax - 1);
dy = dx;
dcy = dcx;

// Main program
rho = 7750.0;
Cp = 500.0;
k = 16.2;
T0 = 30;
T_inf = 30;
T_wb = 100;
h = 100;
Q_vol = 0;
Q_wall = 10000;
alpha = k /(rho * Cp);
dt = 1000
dtc = T_wb - T_inf
unsteadiness_nd = 1;
n = 0;
epsilon = 0.000001

res_history = [];
// Coeffcients
// AE
for j = 2 : jmax - 1
    for i = 1 : imax - 1
        aE(i, j) = k * dy(j)/dcx(i);
    end
end

// AN
for j =1 : jmax - 1
    for i = 2 : imax - 1
        aN(i, j) = k * dx(i)/dcy(j);
    end
end

// AP
for j = 2 : jmax - 1
    for i = 2 : imax - 1
        aP0(i, j) = rho * Cp * dx(i) * dy(j) / dt;
        aP(i, j) = aP0(i, j) + aE(i, j) + aE(i - 1, j) + aN(i, j) + aN(i, j - 1);
    end
end

// Initial conditions
T(2 : imax - 1, 2 : jmax - 1) = T0;

// West Boundary constant wall temperature
T(1 , 1 : jmax) = T_wb;

res_history = [];
//time marching
while unsteadiness_nd > = epsilon
    n = n + 1;
    
    // RE apply boundary conditions for each Gs iteration
    // East Boundary constant heat flux
    for j = 1 : jmax
        T(imax, j) = T(imax - 1, j) + (Q_wall * dcx(imax - 1)/ k);
    end
    
    // North and South Boundary Convection with south being insulated
    for i = 1 : imax
        T(i, 1) = T(i, 2);
        T(i, jmax) = ((k * T(i, jmax - 1)) + (h * dcy(jmax-1) * T_inf)) / (k + h * dcy(jmax - 1));
    end
    T_old = T;
    
    // Source due to GENERATION
    for j = 2 : jmax - 1
        for i = 2 : imax - 1
            b(i, j) = aP0(i, j) * T_old(i, j) + Q_vol * dx(i) * dy(j);
        end
    end
    
    // Gauss-Siedel for each time step
    N = 0;
    Error = 1;
    while Error > = epsilon
        N = N + 1;
        // Re apply Boundaries for each time step
        // East Boundary constant heat flux
        for j = 1 : jmax
            T(imax, j) = T(imax - 1, j) + (Q_wall * dcx(imax - 1)/ k);
        end
        
        // North and South Boundary Convection with south being insulated
        for i = 1 : imax
            T(i, 1) = T(i, 2);
            T(i, jmax) = ((k * T(i, jmax - 1)) + (h * dcy(jmax-1) * T_inf)) / (k + h * dcy(jmax - 1));
        end
        
        T_old_iter = T;
        
        for j = 2: jmax - 1
            for i = 2 : imax - 1
                T(i, j) = aE(i, j) * T(i + 1, j) + aE(i - 1, j) * T(i -1, j) + aN(i, j) * T(i, j + 1) + aN(i, j - 1) * T(i, j - 1) + b(i, j);
                T(i, j) = T(i, j) / aP(i, j);
            end
        end
        Error = max(abs(T - T_old_iter));
    end
    unsteadiness = max(abs(T - T_old)) / dt;
    unsteadiness_nd = unsteadiness * L1 * L1 / (alpha * dtc);
    res_history(n) = unsteadiness_nd;
    printf(" TIME STEP NO %5d, unsteadiness_nd) = %8.5e\n", n, unsteadiness_nd);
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



