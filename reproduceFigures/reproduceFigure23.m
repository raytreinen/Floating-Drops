% Compute the energy of a central, wall, and split wall as rho1 varies 
% between rho2 = 15 and rho0 = 0.
%
% Mason Mault and Ray Treinen, May 2024

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
desiredVol = 0.4;
desiredVolL = desiredVol/2;
desiredVolR = desiredVol - desiredVolL;
% container radius
X = 2;
% density of fluid 1 and 2
rho2 = 15;
% plotFlag = 1 plots central and wall drop per iteration.
% plotFlag = 0 only outputs energy curve.
plotFlag = 0;
%surface tensions
sigma01 = 3;
sigma02 = 7;
sigma12 = 6;
% choose 2 plate angles, set angle to be solved for = 0
gamma01p = 0;
gamma02p = pi/2;
gamma12p = 1.252;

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

numPoints = 50;        % number of points between start and end density

%% Density range to iterate over
rho1Start = 14.9;
rho1End = 0.01;
rhoList = linspace(rho1Start, rho1End, numPoints);

ECentral = zeros(numPoints,1);      % energy lists
EWall = ECentral;
ESplit = EWall;

%% Main loop
for i = 1:numPoints
    fprintf('Iteration %d/%d\n', i, numPoints);

    rho1 = rhoList(i);
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
    ECentral(i) = E;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);
    EWall(i) = E;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, E] = splitWallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p, desiredVolL, desiredVolR);
    ESplit(i) = E;
end

%% Plot central and wall drop energy as functions of rho1
figure(4)
hold on 
plot(rhoList, ECentral, 'k', 'Linewidth', 3)
plot(rhoList, EWall, '--k', 'Linewidth', 3)
% plot(rhoList, ESplit, '-.k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
xlabel("\rho_1", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')