function reversematrix(arr, imax, i, jmax, j)
    if imax< i | jmax < j then
        mprintf("Error in array indexing")
        return
    end
    
    for row = imax : -1 : i
        for col = jmax : -1 : j
            mprintf("%8.5f\t", arr(row, col));
        end
        mprintf("\n");
    end
endfunction


imax = 10; jmax = 10;
L1 = 1; L2 = 1;
dx = L1 / (imax - 1); dy = L2 / (jmax - 1);
h = 100; k = 16.2;
gen = 50000; // Heat generation rate

// Initial Condition
Do = 30 * ones(imax, jmax);

// Boundary Conditions (Constants)
TBW = 100; // West boundary temperature
T_inf = 30; // Ambient temperature

epsilon = 0.0001;
Error = 1;
N = 0;
q_flux = 10000

// Fixed Temperature(West)
Do(1, 1 : jmax ) = TBW;

res_history = [];
// Gauss-Seidel Solver 
while Error >= epsilon
    Do_old = Do;
    N = N + 1
    // Convection(North)
            for i = 1 : imax 
                // Derived from energy balance: -k(dT/dy) = h(T - T_inf)
                Do(i, jmax) = (2 * k * Do(i, jmax-1) + h * dy*T_inf) / (2 * k + h * dy);
                //Insulated(South)
                 // Simple Neuman: T_i,1 = T_i,2
                Do(i, 1) = Do(i, 2);
            end
            
            // Constant Flux(East)
            for j = 1 : jmax
                Do(imax, j) = Do(imax-1, j) + (q_flux * dx / (2 * k)); // Placeholder for East boundary logic
            end
            
            
            for i = 2 : imax - 1
                for j = 2 : jmax - 1
                    Do(i, j) = 0.25 * (Do(i+1, j) + Do(i-1, j) + Do(i, j+1) + Do(i, j-1) + (gen * dx * dy / k));
                end
            end
    Error = max(abs(Do - Do_old));
    res_history(N) = Error;
    
    if N > 2000 then // Safety break
        disp("Convergence failed to reach epsilon within 2000 iterations");
        break;
    end
end

disp("Total Iterations: " + string(N));
disp("Temperature Matrix:");
disp(Do')

X = linspace(0, 1, imax - 1);
Y = linspace(0, 1, jmax - 1);
[X1, Y1] = meshgrid(X, Y)
x = 0:dx:L1;
y = 0:dy:L2;
Xc(2: imax - 1) = (X(2: imax - 1) + X(1: imax - 2)) / 2.0;
Xc(1) = X(1);
Xc(imax) = X(imax - 1);
Yc(2: jmax - 1) = (Y(2: jmax - 1) + Y(1: jmax - 2)) / 2.0;
Yc(1) = Y(1);
Yc(jmax) = Y(jmax - 1);
[x2, y2] = meshgrid(Xc, Yc)
clf();
contourf(x, y, Do, 20);
colorbar(min(Do), max(Do));
plot(X1, Y1, 'k ');
plot(Y1, X1, 'k ');
plot(x2, y2, 'bo');
plot(y2, x2, 'bo '); 
xlabel("Length (L1)");
ylabel("Height (L2)");
title("Temperature Distribution Contour");

scf(2); // Open a new window for the residual plot
clf();
plot(res_history, "b-o");

// Format the plot for better readability
a = gca();
a.log_flags = "nln"; // Logarithmic scale for the Y-axis (Residuals)
xgrid();
xtitle("Convergence History", "Iteration (n)", "Residual (unsteadiness_nd)");


