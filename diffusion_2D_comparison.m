clear
close all
clc

%% Mesh

n_points = 101;
domain_size = 1;
h = domain_size/(n_points-1);

error_req = 1e-6;

omega = 1.5;


%% Jacobi Method

y_jacobi = zeros(n_points,n_points);

y_jacobi(end,:) = 1;

% corner points
y_jacobi(end,1) = 0;
y_jacobi(end,end) = 0;

y_new = y_jacobi;

error_mag = 1;
iterations_jacobi = 0;

error_jacobi = [];

while error_mag > error_req

    for i = 2:n_points-1
        for j = 2:n_points-1

            y_new(i,j) = 0.25*(y_jacobi(i-1,j) + ...
                y_jacobi(i+1,j) + y_jacobi(i,j-1) + ...
                y_jacobi(i,j+1));

        end
    end

    error_mag = 0;

    for i = 2:n_points-1
        for j = 2:n_points-1

            error_mag = error_mag + ...
                abs(y_jacobi(i,j)-y_new(i,j));

        end
    end

    y_jacobi = y_new;

    % keep boundary conditions fixed
    y_jacobi(end,:) = 1;
    y_jacobi(end,1) = 0;
    y_jacobi(end,end) = 0;

    iterations_jacobi = iterations_jacobi + 1;
    error_jacobi(iterations_jacobi) = error_mag;

end


%% Gauss-Seidel Method

y_gs = zeros(n_points,n_points);

y_gs(end,:) = 1;

% corner points
y_gs(end,1) = 0;
y_gs(end,end) = 0;

error_mag = 1;
iterations_gs = 0;

error_gs = [];

while error_mag > error_req

    y_old = y_gs;

    for i = 2:n_points-1
        for j = 2:n_points-1

            y_gs(i,j) = 0.25*(y_gs(i-1,j) + ...
                y_gs(i+1,j) + y_gs(i,j-1) + ...
                y_gs(i,j+1));

        end
    end

    error_mag = 0;

    for i = 2:n_points-1
        for j = 2:n_points-1

            error_mag = error_mag + ...
                abs(y_old(i,j)-y_gs(i,j));

        end
    end

    % keep boundary conditions fixed
    y_gs(end,:) = 1;
    y_gs(end,1) = 0;
    y_gs(end,end) = 0;

    iterations_gs = iterations_gs + 1;
    error_gs(iterations_gs) = error_mag;

end


%% SOR Method

y_sor = zeros(n_points,n_points);

y_sor(end,:) = 1;

% corner points
y_sor(end,1) = 0;
y_sor(end,end) = 0;

error_mag = 1;
iterations_sor = 0;

error_sor = [];

while error_mag > error_req

    y_old = y_sor;

    for i = 2:n_points-1
        for j = 2:n_points-1

            y_gs_value = 0.25*(y_sor(i-1,j) + ...
                y_sor(i+1,j) + y_sor(i,j-1) + ...
                y_sor(i,j+1));

            y_sor(i,j) = (1-omega)*y_sor(i,j) ...
                + omega*y_gs_value;

        end
    end

    error_mag = 0;

    for i = 2:n_points-1
        for j = 2:n_points-1

            error_mag = error_mag + ...
                abs(y_old(i,j)-y_sor(i,j));

        end
    end

    % keep boundary conditions fixed
    y_sor(end,:) = 1;
    y_sor(end,1) = 0;
    y_sor(end,end) = 0;

    iterations_sor = iterations_sor + 1;
    error_sor(iterations_sor) = error_mag;

end


%% Exact Solution

x_dom = ((1:n_points)-1)*h;
y_dom = ((1:n_points)-1)*h;

[X,Y] = meshgrid(x_dom,y_dom);

y_exact = zeros(n_points,n_points);

for n = 1:2:101

    y_exact = y_exact + ...
        (4/pi)*(1/n)*sin(n*pi*X).* ...
        sinh(n*pi*Y)/sinh(n*pi);

end


%% Error with Exact Solution

% Ignore the two discontinuous corner points

exact_error_jacobi = max(max(abs( ...
    y_jacobi(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1))));

exact_error_gs = max(max(abs( ...
    y_gs(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1))));

exact_error_sor = max(max(abs( ...
    y_sor(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1))));


%% Results

fprintf('\n')

fprintf('Jacobi iterations: %d\n',iterations_jacobi);
fprintf('Gauss-Seidel iterations: %d\n',iterations_gs);
fprintf('SOR iterations: %d\n',iterations_sor);

fprintf('\n')

fprintf('Jacobi final error: %.3e\n',error_jacobi(end));
fprintf('Gauss-Seidel final error: %.3e\n',error_gs(end));
fprintf('SOR final error: %.3e\n',error_sor(end));

fprintf('\n')

fprintf('SOR relaxation factor: %.2f\n',omega);

reduction_gs = (iterations_jacobi-iterations_gs) ...
    /iterations_jacobi*100;

reduction_sor = (iterations_jacobi-iterations_sor) ...
    /iterations_jacobi*100;

fprintf('Reduction with Gauss-Seidel: %.2f %%\n',reduction_gs);
fprintf('Reduction with SOR: %.2f %%\n',reduction_sor);

fprintf('\n')

fprintf('Maximum error - Jacobi: %.3e\n',exact_error_jacobi);
fprintf('Maximum error - Gauss-Seidel: %.3e\n',exact_error_gs);
fprintf('Maximum error - SOR: %.3e\n',exact_error_sor);


%% Center Value

center = (n_points+1)/2;

fprintf('\n')

fprintf('Jacobi center value: %.8f\n',y_jacobi(center,center));
fprintf('Gauss-Seidel center value: %.8f\n',y_gs(center,center));
fprintf('SOR center value: %.8f\n',y_sor(center,center));
fprintf('Exact center value: %.8f\n',y_exact(center,center));


%% Jacobi Solution

figure

contourf(X,Y,y_jacobi,12)
colorbar

xlabel('x')
ylabel('y')
title('Laplace Equation - Jacobi Method')


%% Gauss-Seidel Solution

figure

contourf(X,Y,y_gs,12)
colorbar

xlabel('x')
ylabel('y')
title('Laplace Equation - Gauss-Seidel Method')


%% SOR Solution

figure

contourf(X,Y,y_sor,12)
colorbar

xlabel('x')
ylabel('y')
title('Laplace Equation - SOR Method')


%% Exact Solution

figure

contourf(X,Y,y_exact,12)
colorbar

xlabel('x')
ylabel('y')
title('Laplace Equation - Exact Solution')


%% Jacobi Error

figure

contourf(X(2:end-1,2:end-1), ...
    Y(2:end-1,2:end-1), ...
    abs(y_jacobi(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1)),12)

colorbar

xlabel('x')
ylabel('y')
title('Jacobi Error')


%% Gauss-Seidel Error

figure

contourf(X(2:end-1,2:end-1), ...
    Y(2:end-1,2:end-1), ...
    abs(y_gs(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1)),12)

colorbar

xlabel('x')
ylabel('y')
title('Gauss-Seidel Error')


%% SOR Error

figure

contourf(X(2:end-1,2:end-1), ...
    Y(2:end-1,2:end-1), ...
    abs(y_sor(2:end-1,2:end-1) - ...
    y_exact(2:end-1,2:end-1)),12)

colorbar

xlabel('x')
ylabel('y')
title('SOR Error')


%% Convergence Comparison

figure

semilogy(1:iterations_jacobi,error_jacobi,...
    '-','color','b','LineWidth',2)

hold on

semilogy(1:iterations_gs,error_gs,...
    '--','color','r','LineWidth',2)

semilogy(1:iterations_sor,error_sor,...
    '-.','color','k','LineWidth',2)

xlabel('Iteration')
ylabel('Error')

title('Jacobi vs Gauss-Seidel vs SOR')

legend('Jacobi','Gauss-Seidel','SOR')

grid on

hold off


%% Solution Comparison

figure

plot(x_dom,y_jacobi(center,:),...
    '-','color','b','LineWidth',2)

hold on

plot(x_dom,y_gs(center,:),...
    '--','color','r','LineWidth',2)

plot(x_dom,y_sor(center,:),...
    '-.','color','k','LineWidth',2)

plot(x_dom,y_exact(center,:),...
    ':','color','m','LineWidth',2)

xlabel('x')
ylabel('Solution')

title('Numerical Solutions vs Exact Solution')

legend('Jacobi','Gauss-Seidel','SOR','Exact Solution')


hold off