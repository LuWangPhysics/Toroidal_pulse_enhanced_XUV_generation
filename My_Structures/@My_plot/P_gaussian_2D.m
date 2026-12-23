function P_gaussian_2D(obj, EM, C)
    % Define coordinates
    x = linspace(-30*C.lambda0, 30*C.lambda0, 400);
    y = x';
    z = linspace(-25*C.lambda0, 25*C.lambda0, 2000)';
    t0 = 5*2*C.lambda0/C.c;  % time index

    % Compute field (assuming EM.Ex is callable)
    field = EM.Ex(t0, x, 0, z);  % returns a 2D array (z vs x)

    % Plot
    imagesc(x./C.lambda0, z./C.lambda0, field)
    xlabel('x / \lambda_0')
    ylabel('z / \lambda_0')
    set(gca, 'YDir', 'normal')
    title('2D Gaussian Field')
    colorbar
end