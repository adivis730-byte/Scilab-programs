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

imax = 5;
jmax = 5;
L1 = 1;
L2 = 1;
dx = L1 / (imax - 1);
dy = dx;

//Intial Guess
Th = 0.5 * ones(imax, jmax)

//Boundary Conditions
Th(:, 1) = 0;
Th(:, jmax) = 1;
Th(1, :) = 0;
Th(imax, :) = 0;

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
