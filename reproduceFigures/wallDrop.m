function [ux, u, psiu, vx, v, psiv, wx, w, psiw, E] = wallDrop(sigma01, sigma02, sigma12, rho1, rho2, desiredVol, X, plotFlag, gamma02p, gamma01p, gamma12p)

% function [] = wallDrop()
% Mason Mault and Ray Treinen, May 2024
%
% Compute capillary surfaces for three immiscible fluids spanning triple
% points of contact and the container wall.
% The result of this function is three surfaces describing a wall bound
% floating drop in 2d.
%
% Inputs:
%   'sigma01' the surface tension between fluids 0 and 1. 
%   'sigma02' and 'sigma12' are analogous.
%   'rho1' the density of fluid 1, 'rho2' is analogous.
%   'rho0' not included as it is set = 0.
%   'desiredVol' the desired volume of the floating drop.
%   'X' the container radius.
%   'plotFlag' plots if plotFlag = 1, no plot if plotFlag = 0.
%   'gamma02p' the plate contact angle between fluids 0 and 2.
%   'gamma01p' and 'gamma12p' are analogous.
%
% Outputs:
%   ux, u, psiu the Chebyshev points, and the height and inclination angle
%   at those points for physical surface u with volume = desiredVol.
%   vx, v, psiv analogous for physical surface v.
%   wx, w, psiw analogous for physical surface w.
%   'E' total energy of resulting floating drop with volume = desiredVol.
%
% Comments:
%   Surface tensions must satisfy force balance condition, the sum of any 
%   two surface tensions must not exceed the third.
%
%   Lower case surfaces represent physical drops. Upper case surfaces 
%   represent surfaces before reflections or Lagrange multipliers. 
%   The w surface is never reflected or shifted.
%
%   Inclination angles at triple junction:
%   V_incAngle = psibar.
%   U_incAngle = gamma02 - psibar.
%   W_incAngle = psibar + gamma01 - pi.
%
%   Two plate contact angles are used to derive the third, as described
%   in section 2.1 of the paper. In stand alone input, replace the plate
%   angle to be solved for with -1.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stand alone input:
% Ensure block commented out if using inputs.

% desiredVol = 0.4;
% X = 2;
% rho1 = 5;
% rho2 = 15;
% sigma01 = 7.9999;
% sigma02 = 2.0001;
% sigma12 = 6;
% plotFlag = 1;
% gamma01p = 2.1277;
% gamma02p = 0.485;
% gamma12p = -1;
% 
% %% Solve for third plate contact angle
% if gamma01p<=0
%     gamma01p = acos((sigma02*cos(gamma02p) - sigma12*cos(gamma12p))/sigma01);
% elseif gamma02p<=0
%     gamma02p = acos((sigma01*cos(gamma01p) + sigma12*cos(gamma12p))/sigma02);
% elseif gamma12p<=0
%     gamma12p = acos((sigma02*cos(gamma02p) - sigma01*cos(gamma01p))/sigma12);
% end

%% Standardize sigma sum across all test cases
% % Verify sum of sigmas = 16
% if sigma01 + sigma02 + sigma12 ~= 16
%     disp(sigma01 + sigma02 + sigma12)
%     error("sigma sum != 16")
% end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Verify sigmas meet force balance condition
if sigma01 >= sigma02 + sigma12
    error("sigma01 does not meet force balance condition")
elseif sigma12 >= sigma01 + sigma02
    error("sigma12 does not meet force balance condition")
elseif sigma02 >= sigma01 + sigma12
    error("sigma02 does not meet force balance condition")
end

%% Build capillary constants and fluid contact angles
kappa01 = rho1*9.81/sigma01;
kappa02 = rho2*9.81/sigma02;
kappa12 = (rho2 - rho1)*9.81/sigma12;

gamma01 = pi - acos((sigma12^2 + sigma02^2 - sigma01^2)/(2*sigma12*sigma02));
gamma02 = pi - acos((sigma01^2 + sigma12^2 - sigma02^2)/(2*sigma01*sigma12));
gamma12 = 2*pi - gamma01 - gamma02;

%% Solve the problem
psibarGuess = gamma02/2;        % initial guess for psibar
xbarGuess = -desiredVol*4;      % and xbar

xbarFinal = fzero(@(xbar) volMatch(xbar), xbarGuess);   % xbar leading to desiredVol

% Returns surfaces leading to physical drop.
[ux, u, psiu, ellu, nu, vx, v, psiv, ellv, nv, wx, w, psiw, ellw, nw, computedVol] = surfEngine(xbarFinal);

% Plot drop
if plotFlag == 1
    col = '-k';
    figure(2)
    hold on
    plot(chebfun(ux),chebfun(u),col, 'LineWidth',4)
    plot(chebfun(vx),chebfun(v),col, 'LineWidth',4)
    plot(chebfun(wx),chebfun(w),col, 'LineWidth',4)
    axis equal
    ax = gca;
    ax.XAxis.FontSize = 25;
    ax.YAxis.FontSize = 25;
    xlabel("x", 'FontSize', 25, 'FontName', 'Arial')
    ylabel("z", 'FontSize', 25, 'FontName', 'Arial', 'Rotation', 0)
    xlim([-X, X])
else
end

%% Energy computation
surfaceEnergy = 2*(sigma01*ellu + sigma02*ellw + sigma12*ellv);

wettingEnergy = -(sigma01*cos(gamma01p)*(u(1) - v(1)) + sigma02*cos(gamma02p)*w(end) + sigma12*cos(gamma12p)*v(1));

% Clenshaw-Curtis quadrature weights and nodes with respect to arclength.
[~, weightsu] = chebpts(nu, [-ellu ellu]);
[~, weightsv] = chebpts(nv, [-ellv ellv]);
[~, weightsw] = chebpts(nw, [-ellw ellw]);

potentialw = (rho2*9.81/2)*weightsw*(sign(w).*cos(psiw).*w.^2);
potentialu = (rho1*9.81/2)*weightsu*(sign(u).*cos(psiu).*u.^2);
potentialv = ((rho2 - rho1)*9.81/2)*weightsv*(sign(v).*cos(psiv).*v.^2);

potentialEnergy = potentialw + potentialu + potentialv;

E = surfaceEnergy + wettingEnergy + potentialEnergy;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function [] = volMatch()
%
% Call fzero on surfEngine(), resulting in floating drop of desiredVol.
%
% Inputs:
%   'xbar' x axis location of triple junction.
%
% Outputs:
%    volResid the residual of desiredVol and computedVol from surfEngine().

function volResid = volMatch(xbar)
    
    % Numerical wall discarding bad inputs.
    if xbar >= X 
        volResid = 500;
    elseif xbar <= -X
        volResid = -500;
    else
        [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, computedVol] = surfEngine(xbar);
        volResid = computedVol - desiredVol;
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function [] = surfEngine()
%
% Call fzero on surfMatch(), resulting in inclination angle leading to
% capillary surfaces meeting at triple junction. 
% Call spectral method solver, compute volume, apply reflections and
% Lagrange multipliers to build a physical surface (volume will be 
% different than derisedVol).
%
% Inputs:
%   'xbar' x axis location of triple junction.
%
% Outputs:
%   ux, u, psiu the Chebyshev points, height, and inclination angle
%   for physical surface u with volume = computedVol.
%   vx, v, psiv analogous for surface v.
%   wx, w, psiw analogous for surface w.
%   computedVol the volume of the resulting drop.

function [ux, u, psiu, ellu, nu, vx, v, psiv, ellv, nv, wx, w, psiw, ellw, nw, computedVol] = surfEngine(xbar) 

% Inclination angle giving match at triple junction.
psibarEngine = fzero(@(psibar) surfMatch(psibar, xbar), psibarGuess);

% Unshifted surface interfaces U, right half of W, and V 
[ux, U_engineLoop, psiu ,ellu, nu, ~] = ...
symmetric_capillary_2D(-X,xbar,-(gamma01p - (pi/2)),gamma02 - psibarEngine,kappa01);

[wx, w, psiw ,ellw, nw, ~] = ...
symmetric_capillary_2D(xbar,X,psibarEngine + gamma01 - pi,(pi/2) - gamma02p,kappa02);

[vx, V_engineLoop, psiv ,ellv, nv, ~] = ...
symmetric_capillary_2D(-X,xbar,gamma12p - (pi/2),psibarEngine,kappa12);

computedVol = V_engineLoop(end)*(abs(xbar + X)) - (1/kappa12)*(sin(psibarEngine) - sin(gamma12p - (pi/2))) + ...
              U_engineLoop(end)*(abs(xbar + X)) - (1/kappa01)*(sin(gamma02 - psibarEngine) - sin((pi/2) - gamma01p));

% Assign Lagrange multiplier shifted surfaces as physical output
u = ((U_engineLoop(end) + V_engineLoop(end))*((kappa01*sigma01*kappa12*sigma12)/ ...
    (kappa01*sigma01+kappa12*sigma12)))/(kappa01*sigma01) - U_engineLoop;

v =  V_engineLoop - ((U_engineLoop(end) + V_engineLoop(end))*((kappa01*sigma01*kappa12*sigma12) ...
                    /(kappa01*sigma01+kappa12*sigma12)) /  (kappa12*sigma12));

% Assign reflected inclination angle as physical output
psiu = -psiu;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function [] = surfMatch
%
% Compute residual at triple junction of physical surfaces v and w.
%
% Inputs:
%   'psibar' the inclination angle of a capillary surface.
%   'xbar' the location of the triple junction of the floating drop.
% 
% Outputs:
%   out4 the endpoint residual of physical surfaces v and w.

function out4 = surfMatch(psibar, xbar)
        
    % Numerical wall discarding bad inputs.
    if psibar <= 0
        out4 =  -300;
    elseif psibar >= gamma02 
        out4 = 300;
    else
        % Create surface interfaces U, W, and V 
        [~, U_matchLoop, ~ ,~, ~, ~] = ...
        symmetric_capillary_2D(-X,xbar,-(gamma01p - (pi/2)),gamma02 - psibar,kappa01);

        [~, w_matchLoop, ~ ,~, ~, ~] = ...
        symmetric_capillary_2D(xbar,X,psibar + gamma01 - pi,(pi/2) - gamma02p,kappa02);

        [~, V_matchLoop, ~ ,~, ~, ~] = ...
        symmetric_capillary_2D(-X,xbar,gamma12p - (pi/2),psibar,kappa12);

        % Vertically shift V with lagrange multiplier  
        v_matchLoop = V_matchLoop  -  (((U_matchLoop(end) + V_matchLoop(end))* ...
                      ((kappa01*sigma01*kappa12*sigma12)/(kappa01*sigma01 + kappa12*sigma12))) ...
                      / (kappa12*sigma12)) ;

        % Endpoint residual of v and W
        out4 = v_matchLoop(end) - w_matchLoop(1);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

end %end of wallDrop function