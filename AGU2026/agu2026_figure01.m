function fig = agu2026_figure01
% fig = AGU2026_FIGURE01
%
% Make a figure 1 for AGU20226 poster: a map with stations used
%
% Last modified by spipatprathanporn@ucsd.edu, 12/30/2026

% list directories here
dirlist = {'ascensionstackR', ...
           'bermudastack', ...
           'brazilstackR', ...
           'chilestackR', ...
           'dgarstackR', ...
           'guamstack', ...
           'kipapastackR', ...
           'oregonstackR', ...
           'pitcairnstack', ...
           'rarotongastack2', ...
           'sthelenastack', ...
           'wakestack'};

% read stations locations
stlo = nan(size(dirlist));
stla = nan(size(dirlist));
stname = cell(size(dirlist));
for ii = 1:length(dirlist)
    fname = ls2cell(fullfile(getenv('IFILES'), 'SEISMOQUERY', ...
        dirlist{ii}, '*.mat'), 1);
    S = load(fname{end});
    stlo(ii) = S.location(1);
    stla(ii) = S.location(2);
    stname{ii} = S.station;
end
stlo = mod(stlo, 360);

% plot
fig = figure;
set(gcf, 'Units', 'inches', 'Position', [0 1 9 4])
clf
[lons, lats, elev] = bathymetryglobal;
imagesc(lons, lats, elev')
axis xy tight equal
cb = cax2dem([-10000 8000], gca);
set(cb, 'TickDir', 'out', 'FontSize', 11)
set(get(cb, 'Label'), 'String', 'elevation (m)')
hold on
scatter(stlo, stla, 'yellow', 'filled', '^', 'MarkerEdgeColor', 'k')
grid on
xlim([0 360])
ylim([-90 90])
xticks(0:30:360)
yticks(-90:30:90)
xlabel('longitude')
ylabel('latitude')
set(gca, 'FontSize', 11, 'Box', 'on')
set(gcf, 'Renderer', 'painters')
figdisp(mfilename, [], [], 2, [], 'epstopdf');
end
