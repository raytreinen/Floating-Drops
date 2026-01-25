% Compute the energy of a wall and central drop as the desired plate angle 
% varies between its range of physicality. 
%
% Mason Mault and Ray Treinen, May 2024

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
desiredVol = 0.4;
desiredVolL = desiredVol/2;
desiredVolR = desiredVol - desiredVolL;
% container radius
X = 2;
% density of fluid 1 and 2
rho1 = 5;
rho2 = 15;
% plotFlag = 1 plots central and wall drop per iteration.
% plotFlag = 0 only outputs energy curve.
plotFlag = 0;
% surface tensions
sigma01 = 7.9999;
sigma02 = 2.0001;
sigma12 = 6;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Verify sigmas meet force balance condition
if sigma01 >= sigma02 + sigma12
    error("sigma01 does not meet force balance condition")
elseif sigma12 >= sigma01 + sigma02
    error("sigma12 does not meet force balance condition")
elseif sigma02 >= sigma01 + sigma12
    error("sigma02 does not meet force balance condition")
end

numPoints = 50;       % number of points between start and end plate angle

ECentral = zeros(numPoints,1);      % energy lists
EWall = ECentral;
ESplit = EWall;

%% Physical range of drop with respect to plate angle being iterated over (found manually).
plateAngleStart = pi - 0.01;
plateAngleEnd =  0.485                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       ;
plateAngleList = linspace(plateAngleStart, plateAngleEnd, numPoints);

plateAngleSolved = zeros(numPoints,1);      % plate angle being solved for

%% Uncomment fixed plate angle
    gamma01p = 2.1277;
    % gamma02p = pi/2;
    % gamma12p =  pi/2;

%% Main loop
for i = 1:numPoints
    fprintf('Iteration %d/%d\n', i, numPoints);

    % Uncomment plate angle being iterated over
    % gamma01p = plateAngleList(i);
    gamma02p = plateAngleList(i);
    % gamma12p = plateAngleList(i);

    % Uncomment plate angle being solved for
    % gamma01p = acos((sigma02*cos(gamma02p) - sigma12*cos(gamma12p))/sigma01);
    % gamma02p = acos((sigma01*cos(gamma01p) + sigma12*cos(gamma12p))/sigma02);
    gamma12p = acos((sigma02*cos(gamma02p) - sigma01*cos(gamma01p))/sigma12);

    % Assign plate angle being solved for
    plateAngleSolved(i) = gamma12p;

    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
    ECentral(i) = E;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);
    EWall(i) = E;
    % [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, E] = splitWallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p, desiredVolL, desiredVolR);
    % ESplit(i) = E;
end

%% Plot central, wall, and split wall drop energy as functions of plate angle.
% replace respective gammap with plateAngleList or plateAngleSolved.
% comment out fixed plate angle

figure(10)
hold on
plot(plateAngleSolved, ECentral, 'k', 'Linewidth', 3)
hold on 
plot(plateAngleSolved, EWall, '--k', 'Linewidth', 3)
% plot(plateAngleSolved, ESplit, '-.k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
% update per trial
xlabel("\gamma_{1P}^2", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')
xlim([0,pi])

figure(11)
hold on
plot(plateAngleList, ECentral, 'k', 'Linewidth', 3)
hold on 
plot(plateAngleList, EWall, '--k', 'Linewidth', 3)
% plot(plateAngleList, ESplit, '-.k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
% update per trial
xlabel("\gamma_{0P}^2", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')
xlim([0,pi])