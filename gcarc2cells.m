function [cells, lons, lats] = gcarc2cells(lon1, lat1, lon2, lat2, A, ...
    cells, value, method)
% [cells, lons, lats] = GCARC2CELLS(lon1, lat1, lon2, lat2, A, cells, ...
%     value, method)
%
% Computes the path between (lon1,lat1) to (lon2,lat2) and update the
% A x A degree cell the path goes through.
%
% INPUT:
% lon1          origin longitude
% lat1          origin latitude
% lon2          destination longitude
% lat2          destination latitude
% A             cell size in degrees                       [default: 1]
% cells         2-D array of size [180/A 360/A]            [default: []]
% value         value to compare or add to the path        [default: 1]
% method        one of the following: "add" or "max"       [default: 'add']
%
% OUTPUT:
% cells         output 2-D array of size [180/A 360/A]
% lons          list of longitudes of the output cells
% lats          list of latitudes  of the output cells
% 
% Last modified by spipatprathanporn@ucsd.edu, 12/30/2026

defval('A', 1)
defval('cells', [])
defval('value', 1)
defval('method', 'add')

if isempty(cells)
    cells = zeros([180/A 360/A]);
else
    % determine cell size if the input cells is given
    numlats = size(cells,1);
    numlons = size(cells,2);
    if ~mod(numlats/180, 1) && ~mod(numlons/360,1) && ...
            numlats/180 == numlons/360
        A = numlats/180;
    else
        error('cells dimension must be [180n 360n] for a natural number n')
    end
end

% handle north-south great-circle arc
if floorr(mod(lon1,360),A) == floorr(mod(lon2,360),A)
    ilons = floorr(mod(lon1,360),A)/A+1;
    minlat = min(lat1,lat2);
    maxlat = max(lat1,lat2);
    lats = -90+A/2:A:90-A/2;
    ilats = and(lats>floorr(minlat,A), lats<ceilr(maxlat,A));
    if strcmpi(method, 'add')
        cells(ilats,ilons) = cells(ilats,ilons) + value;
    else
        cells(ilats,ilons) = max(cells(ilats,ilons), value);
    end
    return
end

% NOTE: lontrk is from -180 to 180
[lattrk, lontrk] = track2(lat1, lon1, lat2, lon2, [], [], 201);

% check if it cross 0 degree meridian
% if so, move left half to the right so zero meridian is in the middle
if ~(min(lontrk) == lontrk(1) || min(lontrk) == lontrk(end))
    cross0 = false;
    lons = A/2:A:360-A/2;
    lats = -90+A/2:A:90-A/2;
    lontrk = mod(lontrk,360);
    lon1 = mod(lon1,360);
    lon2 = mod(lon2,360);
else
    n2 = size(cells,2);
    cells = [cells(:,n2/2+1:n2), cells(:,1:n2/2)];
    cross0 = true;
    lons = -180+A/2:A:180-A/2;
    lats = -90+A/2:A:90-A/2;
    lon1 = mod(lon1+180,360)-180;
    lon2 = mod(lon2+180,360)-180;
end

% find meridian intersection of the path
lonx = floorr(min(lontrk),A):A:ceilr(max(lontrk),A);
latx = interp1(lontrk, lattrk, lonx);
for ii = 1:length(latx)-1
    ilons = and(lons>lonx(ii), lons<lonx(ii+1));
    minlatx = min(latx(ii),latx(ii+1));
    maxlatx = max(latx(ii),latx(ii+1));
    ilats = and(lats>floorr(minlatx,A), lats<ceilr(maxlatx,A));
    if strcmpi(method, 'add')
        cells(ilats,ilons) = cells(ilats,ilons) + value;
    else
        cells(ilats,ilons) = max(cells(ilats,ilons), value);
    end
end

% put the cells arrangement back to normal
if cross0
    cells = [cells(:,n2/2+1:n2), cells(:,1:n2/2)];
    lons = A/2:A:360-A/2;
end
end

% y = CEILR(x, r)
%
% Round up the value to the multiple of resolution r
function y = ceilr(x, r)
y = ceil(x / r) * r;
end

% y = FLOORR(x, r)
%
% Round down the value to the multiple of resolution r
function y = floorr(x, r)
y = floor(x / r) * r;
end