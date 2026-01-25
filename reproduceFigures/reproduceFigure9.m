% Compute the energy of a wall and central drop in 3d as volume varies. 
%
% Mason Mault and Ray Treinen, December 2024

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% container radius
R = 2;
% density of fluid 1 and 2
rho1 = 1;
rho2 = 15;
% plotFlag = 1 plots central and wall drop per iteration.
% plotFlag = 0 only outputs energy curve.
plotFlag = 0;
% surface tensions
sigma01 = 3;
sigma02 = 7;
sigma12 = 6;
% choose 2 plate angles, set angle to be solved for = 0
gamma01p = -1; 
gamma02p = pi/2;
gamma12p = 1.73324;

if gamma01p<0
    gamma01p = acos((sigma02*cos(gamma02p) - sigma12*cos(gamma12p))/sigma01);
elseif gamma02p<0
    gamma02p = acos((sigma01*cos(gamma01p) + sigma12*cos(gamma12p))/sigma02);
elseif gamma12p<0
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

numPoints = 30;      % number of points between start and end volume

ECentral = zeros(numPoints,1);      % energy lists
EWall = ECentral;

%% Physical range of drop with respect to the plate angle (done manually). 
volumeStart = 0.2; 
volumeEnd = 2;
volumeList = linspace(volumeStart, volumeEnd, numPoints);

%% Main loop
for i = 1:numPoints
    fprintf('Iteration %d/%d\n', i, numPoints);
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop3d(sigma01, sigma02, sigma12, rho1, rho2, volumeList(i), R, plotFlag, gamma02p);
    ECentral(i) = E;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop3d(sigma01, sigma02, sigma12, rho1, rho2, volumeList(i), R, plotFlag, gamma02p, gamma01p, gamma12p);
    EWall(i) = E;
end

% Plot energy vs volume
figure(12)
hold on
plot(volumeList, ECentral, 'k', 'Linewidth', 3)
hold on 
plot(volumeList, EWall, '--k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
xlabel("Volume", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')
xlim([volumeStart - 0.1,volumeEnd + 0.1])
