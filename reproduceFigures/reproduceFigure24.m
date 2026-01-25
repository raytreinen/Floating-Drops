% Find intersections in the density experiment as functions of gamma02 and
% rho1, then trace these intersections while both variables vary
%
% Mason Mault and Ray Treinen May 2025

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

numPoints = 50;      % number of points between start and end density

%% Surface tension ranges to iterate over
sigma01Start = 3.2;
sigma01End = 2.8;
sigma01List = linspace(sigma01Start, sigma01End, numPoints);

sigma02Start = 6.8;
sigma02End = 7.2;
sigma02List = linspace(sigma02Start, sigma02End, numPoints);

sigma12Start = 6;
sigma12End = 6;
sigma12List = linspace(sigma12Start, sigma12End, numPoints);

rootsList = zeros(numPoints, 3);
gamma02List = zeros(numPoints,1);

%% Main loop
% each iteration of the loop performs and computes the roots
% for one density experiment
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
    
   % determine and append gamma02 and roots per density experiment
   gamma02List(i) = pi - acos((sigma01^2 + sigma12^2 - sigma02^2)/(2*sigma01*sigma12));

   [roots] = densityExperimentRootFinder(sigma01, sigma02, sigma12, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);

   rootsList(i,:) = roots;

end

%% Plot gamma02 vs rho1, the density of the drop at which equality occurs
figure; hold on;
% colors = ['r', 'g', 'b'];
for i = 1:3
    % plot(rootsList(:,i), gamma02List,'Color', colors(i), 'DisplayName', ['Trajectory' num2str(i)], 'Linewidth', 3)
    plot(rootsList(:,i), gamma02List, 'k', 'Linewidth', 3)
end

ax = gca;
ax.XAxis.FontSize = 25;
ax.YAxis.FontSize = 25;
xlabel("\rho_{01}", 'FontSize', 25, 'FontName', 'Arial')
ylabel("\gamma_{02}", 'FontSize', 25, 'FontName', 'Arial')