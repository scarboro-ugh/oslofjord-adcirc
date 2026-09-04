% OsloMesh: creat mesh of the Oslo Fjord
% 
% Note that the final mesh was trimmed and slightly edited from this version.
% Parts of Drammensfjord were removed because of instabilities, and the Oscarsborg
% fortress underwater wall was added to the bathymetry around there after meshing.

clearvars; clc;

addpath('..')
addpath(genpath('../utilities/'))
addpath(genpath('../datasets/'))
addpath(genpath('../m_map/'))

%% STEP 1: set mesh extents and set parameters for mesh.
bbox = [11.45 60.05; 11.45 58.97; 10.92 58.90; 10.33 58.94; 10.01 59.03; 10.01 60.05; 11.45 60.05];     % polygon bbox

min_el    = 30;  		% minimum resolution in meters. was 20
max_el    = 30e3; 		% maximum resolution in meters. 
max_el_ns = 50;         % maximum resolution nearshore in meters. was 30
dt        = 1;          % Encourage mesh to be stable at a 1 s timestep
%dt        = 0;          % Automatically set timestep based on nearshore res
grade     = 0.25; 		% mesh grade in decimal percent. was 0.35. move between 0.2/0.3
R         = 3;    		% number of elements to resolve feature width.

%% STEP 2: specify geographical datasets and process the geographical data 
%% to be used later with other OceanMesh classes...
dem       = 'SRTM15+.nc';
%dem       = '/Users/ms/workspace/work/data/norway.nc';
coastline = 'GSHHS_f_L1';
%gdat = geodata('shp',coastline,'bbox',bbox,'h0',min_el,'dem',dem);

%bbox2 = [10.61 59.676; 10.62 59.676; 10.62 59.681; 10.61 59.681; 10.61 59.676];
%bbox2 = [10.62 59.681; 10.62 59.676;  10.61 59.676; 10.61 59.681; 10.62 59.681];
bbox = [10.7 59.4; 10.7 59.3; 10.4 59.3; 10.4 59.4; 10.7 59.4];     % polygon bbox

gdat2 = geodata('shp',coastline,'bbox',bbox,'h0',min_el,'dem',dem);
plot(gdat2,'dem')

%% STEP 3: create an edge function class
fh = edgefx('geodata',gdat,...
            'fs',R,'max_el_ns',max_el_ns,...
            'max_el',max_el,'g',grade,'dt',dt);
        
%% STEP 4: Pass your edgefx class object along with some meshing options and
% build the mesh...
mshopts = meshgen('ef',fh,'bou',gdat,'plot_on',1,'nscreen',5,'proj','trans');
mshopts = mshopts.build; 

%% STEP 5: Plot it and write a triangulation fort.14 compliant file to disk.
% Get out the msh class and put on nodestrings
m = mshopts.grd;
m = interp(m,gdat); % interpolate bathy to the mesh with minimum depth of 1 m
m = make_bc(m,'auto',gdat,'distance'); % make the boundary conditions
plot(m,'type','bd');


%% Interpolate bathymetry and apply tides

m = Make_f15(m,  '05-Sep-2008 12:00', '14-Sep-2008 06:00', 2, 'const', 'major8','tidal_database','../../data/tides/h_tpxo9.v1.nc');

%% Save to fort.14 and fort.15
name = 'OsloFjord';
write(m, name, 'f14');
write(m, name, 'f15');



