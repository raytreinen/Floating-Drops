% Compute the energy of a central, wall, and split wall drop as two surface
% tensions (and in turn gamma02) vary
% 
% Mason Mault and Ray Treinen, January 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
desiredVol = 0.4;
desiredVolL = desiredVol/2;
desiredVolR = desiredVol - desiredVolL;
% container radius
X = 2;
% density of fluid 1 and 2
rho1 = 7.5;
rho2 = 15;
% plotFlag = 1 plots central and wall drop per iteration.
% plotFlag = 0 only outputs energy curve.
plotFlag = 0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

numPoints = 50;     % number of points between start and end density

%% Surface tension ranges to iterate over
sigma01Start = 7.8;
sigma01End = 2.2;
sigma01List = linspace(sigma01Start, sigma01End, numPoints);

sigma02Start = 2.2;
sigma02End = 7.8;
sigma02List = linspace(sigma02Start, sigma02End, numPoints);

sigma12Start = 6;
sigma12End = 6;
sigma12List = linspace(sigma12Start, sigma12End, numPoints);

% rootsList = zeros(numPoints, 3);    
gamma02List = zeros(numPoints,1);       % gamma02 list

ECentral = zeros(numPoints,1);          % energy lists
EWall = ECentral;
ESplit = EWall;

%% Main loop
for i = 1:numPoints
   fprintf('Iteration %d/%d\n', i, numPoints);

   sigma01 = sigma01List(i);
   sigma02 = sigma02List(i);
   sigma12 = sigma12List(i);
   
    %% Verify sigmas meet force balance condition
    if sigma01 >= sigma02 + sigma12
        error("sigma01 does not meet force balance condition")
    elseif sigma12 >= sigma01 + sigma02
        error("sigma12 does not meet force balance condition")
    elseif sigma02 >= sigma01 + sigma12
        error("sigma02 does not meet force balance condition")
    end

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

   [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
   ECentral(i) = E;
   [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);
   EWall(i) = E;
   [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, E] = splitWallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p, desiredVolL, desiredVolR);
   ESplit(i) = E;
    
   % determine and append gamma02
   gamma02List(i) = pi - acos((sigma01^2 + sigma12^2 - sigma02^2)/(2*sigma01*sigma12));

end

%% Plot central, wall, and split wall drop energy as functions of gamma02
figure(47)
hold on 
plot(gamma02List, ECentral, 'k', 'Linewidth', 3)
plot(gamma02List, EWall, '--k', 'Linewidth', 3)
plot(gamma02List, ESplit, '-.k', 'Linewidth', 3)
ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
xlabel("\gamma_{02}", 'FontSize', 25, 'FontName', 'Arial')
ylabel("Energy", 'FontSize', 25, 'FontName', 'Arial')