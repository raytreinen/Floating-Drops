function [rootsFinal] = densityExperimentRootFinder(sigma01, sigma02, sigma12, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p)
%
% Find the intersections of the wall and central drop in the density
% experiment
%
% Mason Mault and Ray Treinen, May 2024
%

% number of points between start and end density
numPoints = 12;

% establish density range to iterate over
% rho start > rho end
rho1Start = 14.9;
rho1End = 0.01;
rhoList = linspace(rho1Start, rho1End, numPoints);

ECentral = zeros(numPoints,1);      % create energy lists
EWall = ECentral;

intervals = [];     % will hold endpoints of intervals containing intersections

%% Main loop
for i = 1:numPoints
    rho1 = rhoList(i);
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
    ECentral(i) = E;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);
    EWall(i) = E;

    if i ~= 1
        if (ECentral(i) - EWall(i))*(ECentral(i - 1) - EWall(i - 1)) < 0
            % store end points
            intervals = [rhoList(i); rhoList(i - 1); intervals];
        end
    end
end

roots = zeros(length(intervals)/2, 1);  % will store rho1 value of intersection

%% Extract the rho1 values of intersection
for j = 1:length(intervals)/2
    roots(j) = fzero(@(rho1) compute_diff(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p), [intervals(2*j), intervals(2*j - 1)]);
end

function diff = compute_diff(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p)

    [~, ~, ~, ~, ~, ~, ~, ~, ~, Ec] = centralDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p);
    [~, ~, ~, ~, ~, ~, ~, ~, ~, Ew] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p);

    diff = Ec - Ew;
end             

rootsFinal = roots;

end
