function h = polarhistogram2(ax, r, theta, nr, ntheta, azmode, gridmode)
% h = POLARHISTOGRAM2(ax, r, theta, nr, ntheta, azmode, gridmode)
%
% Plots 2-D histograms in polar coordinates by sorting the values in radius
% and theta into equally spaced bins.
%
% INPUT:
% ax            target axes                                [default: gca]
% r             radius to distribute among bins
% theta         theta to distribute among bins
% nr            number of radial bins                      [default: 10]
% ntheta        number of theta bins                       [default: 36]
% azmode        whether to plot azimuth rather than theta  [default: false]
% gridmode      whether to plot the grid                   [default: false]
%
% OUTPUT:
% h             axes handle
%
% SEE ALSO:
% POLARHISTOGRAM
%
% Last modified by spipatprathanporn@ucsd.edu, 12/30/2026

defval('ax', gca)
defval('nr', 10)
defval('ntheta', 36)
defval('azmode', false)
defval('gridmode', false)

% distribute data into bins
thetaEdges = linspace(0, 2*pi, ntheta+1);
rEdges = linspace(0, max(r), nr+1);
N = histcounts2(r, theta, rEdges, thetaEdges);
N(N == 0) = NaN;

% defines points on the cocentric rings for the 2-D polar histogram
nsub = 10;
thFine = linspace(0, 2*pi, ntheta*nsub + 1);
Cfine  = repelem(N, 1, nsub);
% pcolor ignores the last row/col
Cfine(end+1, :) = NaN;              
Cfine(:, end+1) = NaN;

[TH, R] = meshgrid(thFine, rEdges);
if azmode
    X = R .* sin(TH);
    Y = R .* cos(TH);
else
    X = R .* cos(TH);
    Y = R .* sin(TH);
end

% plot 2-D polar histogram as pcolor
h = pcolor(ax, X, Y, Cfine, 'EdgeColor', 'none');
cb = colorbar; 
cb.Label.String = 'Counts';

% Polar grid overlay
hold on
if gridmode
    t = linspace(0, 2*pi, 361);
    for rr = rEdges(2:end)
        plot(ax, rr*cos(t), rr*sin(t), 'k-', 'LineWidth', 0.3)
    end
    for tt = thetaEdges(1:end-1)
        if azmode
            plot(ax, [0 max(r)]*sin(tt), [0 max(r)]*cos(tt), 'k-', ...
                'LineWidth', 0.3)
        else
            plot(ax, [0 max(r)]*cos(tt), [0 max(r)]*sin(tt), 'k-', ...
                'LineWidth', 0.3)
        end
    end
    for tt = deg2rad(0:30:330)           % a spoke every 30°
        if azmode
            text(1.08*max(r)*sin(tt), 1.08*max(r)*cos(tt), ...
                 sprintf('%d°', round(rad2deg(tt))), ...
                 'HorizontalAlignment', 'center')
        else
            text(1.08*max(r)*cos(tt), 1.08*max(r)*sin(tt), ...
                 sprintf('%d°', round(rad2deg(tt))), ...
                 'HorizontalAlignment', 'center')
        end
    end
end
hold off
end