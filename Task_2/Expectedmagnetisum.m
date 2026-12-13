clear;
clc;
close all;

rng(42);

% Set parameters for simulation
N_values = [10,50,100,500,1000];
    
M = 1000000;
burn_in = 100000;

%initialise

temperatures = linspace(0.5,6,100);

expected_magnetisation = zeros(length(N_values),length(temperatures));
 %set figure parameters
figure('Color','w','Position',[100 100 1000 500]);
hold on;

for i = 1:length(N_values) %loo throguh N values
    N = N_values(i);
    initial_spins = 2*randi([0,1],1,N)-1; %create initial spin 
    
    for j = 1:length(temperatures) %loop throguh temperatures for each N


        T = temperatures(j);


        [magnetisations, ~, ~, ~] = metropolis_ising_optimised(N,T,M,initial_spins); %get magnetisations with function

        magnetisations = magnetisations(burn_in+1:end); %discard burn in

        expected_magnetisation(i,j) = mean(abs(magnetisations));  %get abs mean
    end

    plot(temperatures,expected_magnetisation(i,:), 'LineWidth',2,'DisplayName',sprintf('N = %d',N));





end

%label axis and adjsut font sizes
xlabel('Temperature, T');
ylabel('Expected absolute magnetisation, $E[|\mu|]$','Interpreter','latex');

legend('Location','northeast', ...
    'FontSize',16, ...
    'Box','off');

xlim([0.5 6]);
yticks(0:0.2:1);
grid on;
set(gca, ...
    'FontSize',22, ...
    'FontName','Times New Roman', ...
    'LineWidth',0.8, ...
    'GridAlpha',0.12, ...
    'TickDir','out');

hold off;