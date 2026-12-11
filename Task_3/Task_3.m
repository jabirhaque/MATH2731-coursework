TValues = (0.4:0.2:5.6);
burnIn = 1500;
numSweeps = 3500;
numRuns = 4;

% Effect of interaction strength 
N = 100;
aValues = [1.5, 1.75, 2, 2.5, 3];

rng(1);  % Same seed each time

% Arrays for the results
meanMag = zeros(length(aValues),length(TValues));
SE = zeros(size(meanMag));
initialGap = zeros(size(meanMag));

for ia = 1:(length(aValues))

    a = aValues(ia);
    J = makeJ(N,a);

    for it = 1:(length(TValues))

        [meanMag(ia,it),SE(ia,it), ...
            initialGap(ia,it)] = ising( ...
            J,TValues(it),burnIn,numSweeps,numRuns);

    end
end

% Plot the results
figure('Color','w');
hold on;

for i = 1:(length(aValues))

    errorbar(TValues,meanMag(i,:),SE(i,:),'-o', ...
        'LineWidth',1.5,'MarkerSize',4);

end

legend('a = 1.5','a = 1.75','a = 2','a = 2.5','a = 3', ...
    'Location','northeast','Color','w','TextColor','k');

plotAxes();
set(gca,'FontSize',12);

% Phase transition analysis

NValues = [25, 50, 100, 200];
aValues = [1.5, 2.5];

rng(2);  % Seed for this part

% Arrays for each N, T and a
meanMag = zeros(length(NValues),length(TValues),length(aValues));
SE = zeros(size(meanMag));
initialGap = zeros(size(meanMag));

for ia = 1:(length(aValues))
    a = aValues(ia);
    for iN = 1:(length(NValues))
        N = NValues(iN);
        J = makeJ(N,a);
        for it = 1:(length(TValues))
            [meanMag(iN,it,ia),SE(iN,it,ia), ...
                initialGap(iN,it,ia)] = ising( ...
                J,TValues(it),burnIn,numSweeps,numRuns);
        end
    end
end

% Plot for both values of a
figure('Color','w','Position',[100,100,1000,400]);
for ia = 1:(length(aValues))
    subplot(1,2,ia);
    hold on;
    for iN = 1:(length(NValues))
        errorbar(TValues,meanMag(iN,:,ia), ...
            SE(iN,:,ia),'-o', ...
            'LineWidth',1.5,'MarkerSize',4);
    end
    title(['a = ',num2str(aValues(ia))],'Color','k');
    legend('N = 25','N = 50','N = 100','N = 200', ...
        'Location','northeast','Color','w','TextColor','k');
    plotAxes();
end
% Find where the magnetisation drops fastest
dT = (TValues(2) - TValues(1));
transitionT = zeros(length(NValues),length(aValues));
maxSlope = zeros(size(transitionT));
for ia = 1:(length(aValues))
    for iN = 1:(length(NValues))
        m = meanMag(iN,:,ia);
        % Central difference
        dm = (m(3:end) - m(1:(end-2)))/(2*dT);
        [maxSlope(iN,ia),index] = max(-dm);
        transitionT(iN,ia) = TValues((index+1));
    end
end

function J = makeJ(N,a)
    % Find shortest distance around the ring
    d = abs((1:N)' - (1:N));
    d = min(d,(N-d));
    J = zeros(N);  % Diagonal stays zero
    J(d > 0) = d(d > 0).^(-a);
end

function [meanMag,SE,initialGap] = ising(J,T,burnIn,numSweeps,numRuns)
    N = size(J,1);
    mRun = zeros(numRuns,1);  % Mean for each run
    for run = 1:numRuns
        % Start with all +1, all -1 or random spins
        if (run == 1)
            spins = ones(N,1);
        elseif (run == 2)
            spins = -ones(N,1);
        else
            spins = (2*randi([0,1],N,1)) - 1;
        end
        h = (J*spins);  % Local fields
        mag = sum(spins);
        sumMag = 0;
        for sweep = 1:(burnIn+numSweeps)
            % Pick N sites per sweep
            sites = randi(N,N,1);
            u = rand(N,1);
            for k = 1:N
                i = sites(k);
                s = spins(i);
                % Compute energy change if spin i is flipped
                dE = (2*s)*h(i);
                % Accept if the energy falls or with probability exp(-dE/T)
                if (dE <= 0) || (u(k) < exp((-dE)/T))
                    spins(i) = -s;
                    mag = mag - (2*s);
                    % Use spin before the flip
                    h = h - ((2*s)*J(:,i));
                end
            end
            % Only count sweeps after burnIn
            if (sweep > burnIn)
                sumMag = sumMag + abs((mag/N));
            end
        end
        mRun(run) = (sumMag/numSweeps);
    end
    meanMag = mean(mRun);
    SE = (std(mRun)/sqrt(numRuns));
    % Comparing ordered and random starts
    initialGap = abs((mean(mRun(1:2)) - mean(mRun(3:4))));
end

function plotAxes()
    % format the axes for both graphs
    xlabel('Temperature, T');
    ylabel('E[|\mu|]','Interpreter','tex');
    xlim([0,6]);
    ylim([0,1.05]);
    set(gca,'Color','w','XColor','k','YColor','k');
    grid on;
    box on;
    hold off;
end