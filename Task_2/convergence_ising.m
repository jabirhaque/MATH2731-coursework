clear;
clc;
rng(42);

N = 10;
T = 2;

burn_in = 10000;

M_values = [1000, 5000, 10000, 50000, 100000, 500000];

repetitions = 20;

TV_distances = zeros(length(M_values), repetitions);

exact_mu_probs = exact_mu_distribution(N, T);

for k = 1:length(M_values)
    M = M_values(k);

    for r = 1:repetitions
        initial_spins = 2*randi([0, 1], 1, N)-1;
        magnetisations = metropolis_ising_optimised(N, T, M + burn_in, initial_spins);
        magnetisations = magnetisations(burn_in+1:end);
        empirical_mu_probs = empirical_mu_distribution(magnetisations, N);

        assert(length(magnetisations) == M);
        assert(abs(sum(empirical_mu_probs) - 1) < 1e-10);
        assert(isequal(size(exact_mu_probs), size(empirical_mu_probs)));

        TV_distances(k, r) = 1/2 * sum(abs(exact_mu_probs - empirical_mu_probs));
    end
end

mean_TV = mean(TV_distances, 2);
std_TV = std(TV_distances, 0, 2);
SE_TV = std_TV/sqrt(repetitions);

coefficients = polyfit(log(M_values), log(mean_TV), 1);

p = coefficients(1);
C = exp(coefficients(2));

fitted_TV = C * M_values.^p;

theoretical_TV = mean_TV(1) * (M_values / M_values(1)).^(-0.5);

figure('Color', 'white', 'Units', 'centimeters','Position', [2 2 12 7.5]);

hold on;

errorbar(M_values, mean_TV, SE_TV, 'o', 'Color', [0.15 0.35 0.65], 'MarkerFaceColor', [0.15 0.35 0.65], 'MarkerSize', 6, 'LineWidth', 1.5, 'CapSize', 7);

plot(M_values, fitted_TV, '--', 'Color', [0.85 0.40 0.15], 'LineWidth', 2);

plot(M_values, theoretical_TV, ':k', 'LineWidth', 2);

set(gca, 'XScale', 'log', 'YScale', 'log', 'Color', 'white', 'XColor', 'black', 'YColor', 'black', 'FontSize', 15, 'LineWidth', 0.8, 'XMinorGrid', 'off', 'YMinorGrid', 'off', 'GridColor', 'black', 'GridAlpha', 0.1);

xlabel('Retained samples, $M$', 'Interpreter', 'latex', 'Color', 'black', 'FontSize', 16);

ylabel('Mean TV distance', 'Color', 'black', 'FontSize', 16);

legend('Mean TV $\pm$ SE', sprintf('Fit: $M^{%.3f}$', p), 'Reference: $M^{-1/2}$', 'Interpreter', 'latex', 'Location', 'northeast', 'Color', 'white', 'TextColor', 'black', 'FontSize', 14, 'Box', 'off');

grid on;

box on;
hold off;

fprintf('Convergence exponent: %.6f\n', p);
fprintf('Fitted constant: %.6f\n', C);

exportgraphics(gcf, 'ising_convergence.pdf', 'ContentType', 'vector', 'BackgroundColor', 'white');   