% MATLAB code to define r_a(tau), g_a(tau), and h_a(tau)

% Function definitions
r_a = @(tau, a) 1 - exp(-a * abs(tau));       % r_a(tau)
g_a = @(tau, a) a * abs(tau);                % g_a(tau)
h_a = @(tau, a) a * abs(tau) - 1 + exp(-a * abs(tau)); % h_a(tau)

% Example usage
a = 500;  % Choose the parameter a (steepness of the valley)
tau = linspace(-2, 2, 1000); % Range of tau for visualization

% Calculate function values
r_a_vals = r_a(tau, a);
g_a_vals = g_a(tau, a);
h_a_vals = h_a(tau, a);

% Plot the functions
figure;

% Plot r_a(tau)
subplot(3,1,1);
plot(tau, r_a_vals, 'r', 'LineWidth', 1.5);
xlabel('\tau'); ylabel('r_a(\tau)');
title(['r_a(\tau) with a = ', num2str(a)]);
grid on;

% Plot g_a(tau)
subplot(3,1,2);
plot(tau, g_a_vals, 'g', 'LineWidth', 1.5);
xlabel('\tau'); ylabel('g_a(\tau)');
title(['g_a(\tau) with a = ', num2str(a)]);
grid on;

% Plot h_a(tau)
subplot(3,1,3);
plot(tau, h_a_vals, 'b', 'LineWidth', 1.5);
xlabel('\tau'); ylabel('h_a(\tau)');
title(['h_a(\tau) with a = ', num2str(a)]);
grid on;
