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

imax = 10;
jmax = 10;
L1 = 1;
L2 = 1;
dx = L1 / (imax - 1);
dy = dx;

//Intial Guess
Th = 0.5 * ones(imax, jmax)

//Boundary Conditions
Th(:, 1) = 1;
Th(:, jmax) = 1;
Th(1, :) =1;
Th(imax, :) = 1;

//Error Range
epsilon = 0.0001;
N = 0;
Error = 1;

//Gauss-Siedel
while Error >= epsilon
    Th_old = Th
    N = N + 1
    for j = 2 : jmax - 1
        for i = 2 : imax - 1
            Th(i, j) = Th(i + 1, j) + Th(i - 1, j) + Th(i, j + 1) + Th(i, j - 1);
            Th(i, j) = Th(i, j)/4
        end
    end
    Error = max(abs(Th - Th_old))
end
Th = round(Th * 10000)/10000

//Final Display
 reversematrix(Th, imax, 1, jmax, 1)
 
clf();
[rows, cols] = size(Th);
x_axis = linspace(0, L1, rows);
y_axis = linspace(0, L2, cols);
contourf(x_axis, y_axis, Th, 10);
colorbar(min(Th), max(Th));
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
