% Computes the energy of the split drop as the percent volume in one drop
% runs from 0% to 100%. 
% Mason Mault and Ray Treinen, July 2024

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
desiredVol = 1;
% container radius
X = 2;
% density of fluid 1 and 2
rho1 = 6;
rho2 = 15;
% plotFlag = 1 plots central and wall drop per iteration.
% plotFlag = 0 only outputs energy curve.
plotFlag = 0;
%surface tensions
sigma01 = 7;
sigma02 = 3;
sigma12 = 6;
% choose 2 plate angles, set angle to be solved for = 0
gamma01p = 0;
gamma02p = pi/2;
gamma12p = pi - 0.01;

if gamma01p==0
    gamma01p = acos((sigma02*cos(gamma02p) - sigma12*cos(gamma12p))/sigma01);
elseif gamma02p==0
    gamma02p = acos((sigma01*cos(gamma01p) + sigma12*cos(gamma12p))/sigma02);
elseif gamma12p==0
    gamma12p = acos((sigma02*cos(gamma02p) - sigma01*cos(gamma01p))/sigma12);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Verify sigmas meet force balance condition
if sigma01 >= sigma02 + sigma12
    error("sigma01 does not meet force balance condition")
elseif sigma12 >= sigma01 + sigma02
    error("sigma12 does not meet force balance condition")
elseif sigma02 >= sigma01 + sigma12
    error("sigma02 does not meet force balance condition")
end

numPoints = 50;     % number of points between start and end volume

%% Volume ranges to iterate over
startVol = desiredVol/numPoints + 0.05;
volLList = linspace(startVol, desiredVol , numPoints);
volRList = desiredVol - volLList;
volLList = volLList - startVol/2;
volRList = volRList + startVol/2;

ESplit = zeros(numPoints,1);        % energy lists
ECentral = ESplit;
EWall = ESplit;

% Central and split wall fixed in this experiment
[~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
ECentral(:) = E;
[~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);
EWall(:) = E;

%% Main loop
for i = 1:numPoints
    fprintf('Iteration %d/%d\n', i, numPoints);

    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, E] = splitWallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p, volLList(i), volRList(i));
    ESplit(i) = E;
end

% y limits
limList = [ECentral(1), ESplit(1), ESplit(numPoints/2)];
ylimTop = max(limList);
ylimBot = min(limList);

%% Plot central and wall drop energy as functions of rho1
figure(4)
hold on 
plot(volLList, ESplit, '-.k', 'Linewidth', 3)
plot(volLList, ECentral, 'k', 'Linewidth', 3)
% plot(volLList, EWall, '--k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
xlabel("Volume in Left Drop", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')
xlim([volLList(1) - 0.1,volLList(end) + 0.1])
ylim([ylimBot - 1, ylimTop + 0.5])