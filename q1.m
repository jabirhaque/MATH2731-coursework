clear; clc; close all;
rng(42);

% Target density and normalizing constant
unnorm_density = @(x) (x >= 0 & x <= 1) .* (exp(-5 * (x - 0.5).^2) .* cos(3 * pi * x) + 1);
norm_const = integral(unnorm_density, 0, 1);
target_pdf = @(x) unnorm_density(x) / norm_const;

% Metropolis-Hastings sampler
num_iters = 50000;
burn_in_len = 5000;
step_std = 0.2;
init_state = 0.05;

chain = zeros(num_iters, 1);
chain(1) = init_state;
num_accepted = 0;

for step = 1:(num_iters - 1)
    curr_val = chain(step);
    cand_val = curr_val + step_std * randn();

    if cand_val >= 0 && cand_val <= 1
        accept_prob = min(1, unnorm_density(cand_val) / unnorm_density(curr_val));
    else
        accept_prob = 0;
    end

    if rand() <= accept_prob
        chain(step + 1) = cand_val;
        num_accepted = num_accepted + 1;
    else
        chain(step + 1) = curr_val;
    end
end

accept_ratio = num_accepted / (num_iters - 1);
fprintf('Acceptance rate (sigma = %.2f): %.2f%%\n', step_std, 100 * accept_ratio);

% Visualization
figure('Position', [100, 100, 1000, 750]);

subplot(2, 2, 1);
plot(1:1000, chain(1:1000), 'LineWidth', 0.8);
ylim([0, 1]);
xlabel('Iteration');
ylabel('x_t');
title('Trace Plot (First 1,000 Iterations)');
grid on;

subplot(2, 2, 2);
plot(1:num_iters, chain, 'LineWidth', 0.3);
ylim([0, 1]);
xlabel('Iteration');
ylabel('x_t');
title(sprintf('Full Trace Plot (Acceptance Rate = %.1f%%)', 100 * accept_ratio));
grid on;

subplot(2, 2, [3, 4]);
valid_samples = chain((burn_in_len + 1):end);
histogram(valid_samples, 50, 'Normalization', 'pdf', ...
    'FaceColor', [0.3, 0.6, 0.85], 'EdgeColor', 'white');
hold on;

eval_grid = linspace(0, 1, 500);
plot(eval_grid, target_pdf(eval_grid), 'r-', 'LineWidth', 2.2);
hold off;

xlim([0, 1]);
xlabel('x');
ylabel('Probability Density');
title(sprintf('Sample Histogram (N = %d, Burn-in = %d) vs. True Density p(x)', num_iters, burn_in_len));
legend('MH Sample Histogram', 'True Normalized Density p(x)', 'Location', 'northeast');
grid on;