function visualizestack(ddir)
% VISUALIZESTACK(ddir)
%
% Plots the maps of events and average STA/LTA ratio of T-wave binned at
% 1x1 and 3x3 degrees.
%
% INPUT:
% ddir          directory to the STALTASTACK run
%
% SEE ALSO:
% QUERYSTACK, READQUERYSTACK, STALTASTACK
%
% Last modified by spipatprathanporn@ucsd.edu, 12/30/2026

% loads the results from staltastack
fname = fullfile(ddir, 'staltastack_output.mat');
load(fname, 'station', 'location', 'evs_str')
evs_str.ratio_maxT(isnan(evs_str.ratio_maxT)) = 0;

% loads the global bathymetry
[lons,lats,elev] = bathymetryglobal;

% computes the location within 3 degrees from the ocean
[~,~,isocean] = isoceanmap(1, 3);
isocean = isocean';

% counts the number of events in ocean bins
M = histcounts2(mod(evs_str.PreferredLongitude, 360), ...
    evs_str.PreferredLatitude, 0:1:360, -90:1:90);
M = M .* isocean;
M_smooth = conv2(M, ones(3));
M_smooth = M_smooth(2:end-1,2:end-1);
numevents = sum(M, 'all');

% computesthe average STA/LTA ratio
ratio_maxT_raw = zeros(size(M));
for ii = 1:length(evs_str.ratio_maxT)
    i1 = ceil(mod(evs_str.PreferredLongitude(ii),360));
    i2 = ceil(evs_str.PreferredLatitude(ii)+90);
    ratio_maxT_raw(i1,i2) = ratio_maxT_raw(i1,i2) + evs_str.ratio_maxT(ii);
end
ratio_maxT_raw = ratio_maxT_raw .* isocean;
ratio_maxT_smooth = conv2(ratio_maxT_raw, ones(3));
ratio_maxT_smooth = ratio_maxT_smooth(2:end-1,2:end-1);

ratio_maxT_avg = ratio_maxT_raw ./ M;
ratio_maxT_avg_smooth = ratio_maxT_smooth ./ M_smooth;

% 1x1 bin-average STA/LTA
figure(1)
clf
set(gcf, 'Units', 'inches', 'Position', [0 1 11 5.5])
ax = subplot('Position', [0.08 0.10 0.88 0.85]);
imagesc(minmax(lons), minmax(lats), elev')
axis xy
axis tight
axis equal
cb = cax2dem([-1 1] * 8000);
delete(cb)
set(ax, 'FontSize', 11, 'TickDir', 'out', 'Box', 'on')
xlabel('longitude')
ylabel('latitude')
xlim([0 360])
ylim([-90 90])
xticks(0:30:360)
yticks(-90:30:90)
title(sprintf('M5.0+ | %s | %d-%d | average STA/LTA | %d events', ...
    station, min(evs_str.dt_origin).Year, max(evs_str.dt_origin).Year, ...
    numevents))

ax2 = addlayeraxes(ax);
im = imagesc(ax2, [0.5 359.5], [-89.5 89.5], ratio_maxT_avg');
set(im, 'AlphaData', ~isnan(ratio_maxT_avg'))
hold on
grid on
plotcont;
h = plotplates;
set(h, 'Color', [0 0 0.75], 'LineWidth', 0.75);
st = scatter(ax2, mod(location(1), 360), location(2), 60, [1 1 0], ...
    'filled', '^', 'MarkerEdgeColor', 'k');
clim([0.5 5])
cbase = [1 1 1; 1 0.8 0.3; 1 0 0; 1 0 1; 0.5 0 1; 0.2 0.8 1];
colormap(ax2, interp1(linspace(0,255,6), cbase, 0:255))
cb = colorbar;
set(cb, 'TickDir', 'out', 'FontSize', 11)
set(get(cb, 'Label'), 'String', 'bin-averaged STA/LTA ratio')
xlim([0 360])
ylim([-90 90])
pause(0.1)
set(ax, 'Position', get(ax2, 'Position'))

set(gcf, 'Renderer', 'painters')
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_average_T-phase.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);

% smoothed bin-averaged STA/LTA
pause(0.1)
delete(im)
im = imagesc(ax2, [0.5 359.5], [-89.5 89.5], ratio_maxT_avg_smooth');
set(im, 'AlphaData', ~isnan(ratio_maxT_avg_smooth'))
uistack(im, 'bottom')
set(get(cb, 'Label'), 'String', 'smoothed bin-averaged STA/LTA ratio')
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_average_T-phase_smoothed.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);

% number of Earthquakes
pause(0.1)
delete(im)
im = imagesc(ax2, [0.5 359.5], [-89.5 89.5], M');
set(im, 'AlphaData', (M' > 0))
uistack(im, 'bottom')
clim(ax2, 'auto')
set(get(cb, 'Label'), 'String', 'number of earthquakes in 1x1 degree box')
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_earthquake_density.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);

% smoothed number of Earthquakes
pause(0.1)
delete(im)
im = imagesc(ax2, [0.5 359.5], [-89.5 89.5], M_smooth');
set(im, 'AlphaData', (M_smooth' > 0))
uistack(im, 'bottom')
clim(ax2, 'auto')
set(get(cb, 'Label'), 'String', 'number of earthquakes in 3x3 degree box')
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_earthquake_density_smoothed.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);

%% radial plots
% remove obviously land events
[lons, lats, isocean] = isoceanmap(1/2, 3, 0);
lons = [-0.5 lons 360.5];
isocean = [isocean(:,end), isocean, isocean(:,1)];
wh = interp2(lons, lats, isocean, ...
    mod([evs_str.PreferredLongitude], 360), ...
    [evs_str.PreferredLatitude], 'nearest');

r = evs_str.distdeg(wh);
baz = azimuth(location(2), location(1), evs_str.PreferredLatitude(wh), ...
    evs_str.PreferredLongitude(wh));

ntheta = 360;
nr = 100;
thetaEdges = linspace(0, 360, ntheta+1);
rEdges = linspace(0, 100, nr+1);

% counts the number of events in radial ocean bins
N0 = histcounts2(r, baz, rEdges, thetaEdges);
% reduce the back-azimuthal resolution as the radius approached zero
N = reducebinresolution(N0);
N(N<1) = NaN;

ratio_maxT = evs_str.ratio_maxT(wh);
polar_ratio_maxT_raw = zeros(size(N0));
for ii = 1:length(evs_str.ratio_maxT(wh))
    i1 = ceil(r(ii));
    i2 = max(1,ceil(mod(baz(ii),360)));
    polar_ratio_maxT_raw(i1,i2) = polar_ratio_maxT_raw(i1,i2) + ratio_maxT(ii);
end
polar_ratio_maxT_raw = reducebinresolution(polar_ratio_maxT_raw);
polar_ratio_maxT_avg = polar_ratio_maxT_raw ./ N;

% making a new figure
% number of earthquakes in 1x1 degree box
figure(2)
clf
set(gcf, 'Units', 'inches', 'Position', [0 1 10 8])
ax3 = polarbasemap2(gca, 100, location(1), location(2), true);
xp = get(ax3.Children(1), 'XData');
yp = get(ax3.Children(1), 'YData');
delete(ax3.Children(1))
% title(ax3, sprintf('M5.0+ | %s | %d-%d | earthquake density | %d events', ...
%     station, min(evs_str.dt_origin).Year, max(evs_str.dt_origin).Year, ...
%     numevents))
ax4 = addlayeraxes(ax3);
h = polarpcolor(ax4, N, rEdges, thetaEdges, true, 'EdgeColor', 'none');
clim(ax4, 'auto')
cb = colorbar; 
set(get(cb, 'Label'), 'String', 'number of earthquakes in 1x1 degree box');
set(cb, 'FontSize', 12)
set(ax3, 'Position', get(ax4, 'Position'))
colormap(ax4, interp1(linspace(0,255,6), cbase, 0:255))
set(get(ax4, 'XAxis'), 'Visible', 'off')
set(get(ax4, 'YAxis'), 'Visible', 'off')
hold on
plot(xp, yp, 'Color', [0 0 0.5])
scatter(ax4, 0, 0, 300, [1 1 0], ...
    'filled', '^', 'MarkerEdgeColor', 'k');
set(gcf, 'Renderer', 'painters')
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_earthquake_density_polar.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);


% 1x1 bin-average STA/LTA
pause(0.1)
% title(ax3, sprintf('M5.0+ | %s | %d-%d | average STA/LTA | %d events', ...
%     station, min(evs_str.dt_origin).Year, max(evs_str.dt_origin).Year, ...
%     numevents))
delete(h)
h = polarpcolor(ax4, polar_ratio_maxT_avg, rEdges, thetaEdges, true, 'EdgeColor', 'none');
clim(ax4, [0.5 5])
uistack(h, 'bottom')
set(get(cb, 'Label'), 'String', 'bin-averaged STA/LTA ratio', 'FontSize', 12);
exportgraphics(gcf, fullfile(getenv('EPS'), ...
    sprintf('%s_%s_averaged_T-phase_polar.pdf', mfilename, ...
    station)), 'ContentType', 'image', 'Resolution', 600, 'Padding', 0);

end

% reduce the back-azimuthal resolution as the radius approached zero
function A = reducebinresolution(A)
ntheta = 360;
for ii = 1:1
    for jj = 1:4
        jbegin = round((jj-1)*ntheta/4)+1;
        jend = round(jj*ntheta/4);
        A(ii,jbegin:jend) = sum(A(ii,jbegin:jend));
    end
end
for ii = 2:5
    for jj = 1:12
        jbegin = round((jj-1)*ntheta/12)+1;
        jend = round(jj*ntheta/12);
        A(ii,jbegin:jend) = sum(A(ii,jbegin:jend));
    end
end
for ii = 6:11
    for jj = 1:36
        jbegin = round((jj-1)*ntheta/36)+1;
        jend = round(jj*ntheta/36);
        A(ii,jbegin:jend) = sum(A(ii,jbegin:jend));
    end
end
for ii = 12:29
    for jj = 1:72
        jbegin = round((jj-1)*ntheta/72)+1;
        jend = round(jj*ntheta/72);
        A(ii,jbegin:jend) = sum(A(ii,jbegin:jend));
    end
end
for ii = 30:59
    for jj = 1:180
        jbegin = round((jj-1)*ntheta/180)+1;
        jend = round(jj*ntheta/180);
        A(ii,jbegin:jend) = sum(A(ii,jbegin:jend));
    end
end
end

function h = polarpcolor(ax, A, rEdges, thetaEdges, azmode, varargin)
nsub = 10;
thFine = linspace(0, 2*pi, (length(thetaEdges)-1)*nsub + 1);
Cfine  = repelem(A, 1, nsub);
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

h = pcolor(ax, X, Y, Cfine, varargin{:});
end