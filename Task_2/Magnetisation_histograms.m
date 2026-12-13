clear;
clc;
close all;

rng(42);

%set parameters for simulation
N = 10;
M=1000000;
burn_in = 100000;
initial_spins = 2*randi([0,1],1,N)-1;

temperatures = [0.5,1,2,5];
figure('Color','w','Position',[100 100 1000 600]);

tl = tiledlayout(2,2, 'TileSpacing','compact', 'Padding','compact');  %create tiled layout and save space
%loop through temperatures
for j = 1:length(temperatures)
    T = temperatures(j);
    [magnetisations, ~, ~, ~] = metropolis_ising_optimised(N,T,M,initial_spins);
    magnetisations = magnetisations(burn_in+1:end); %discard burn in

    nexttile;
    histogram(magnetisations, 'BinEdges', -1-1/N:2/N:1+1/N, 'Normalization','probability'); %creates bins that have each possible magnetidation at the centre and then normalises it

    %general graph formatting
    xlabel('Magnetisation, \mu');
    ylabel('Probability');

    title(sprintf('T = %.1f',T));

    xlim([-1.15 1.15]);
    ylim([0 1]);
    xticks(-1:0.5:1);
    yticks(0:0.25:1);
    grid on;
    set(gca, 'FontSize',18, 'FontName','Times New Roman', 'LineWidth',0.8, 'GridAlpha',0.12,'TickDir','out');
end


