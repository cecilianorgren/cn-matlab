% model_box_stub_sph.m
%
% Defines and runs a model for a box with a stub and a sphere

Vs = 5; % Satellite potential
Vp = -1;  % Potential of the probe sphere

% Define the s/c box, centred on the origin:
a = 112;
b = 111;
c = 110;
dl = 30;
softcorn = 1;
wbox = 3;
sc = obj_box(Vs,wbox,a,b,c,dl,softcorn);

% Define a boom at s/c potential:
boom1.Rb = 2; % Boom radius [cm]
boom1.Lb = 200; % Boom length [cm]
boom1.b0 = [0.*a 0.45*b 0.505*c]; 
boom1.b1 = boom1.b0 + [0 0 boom1.Lb]; % Boom ends [cm]
boom1.wb = 3; % Method for assigning field points, see field_points.m
boom1.bshape = 2; % Cylinder cross section (2 = square, 3 = hexagon etc)
boom1.dLb = 20; % [cm] unit length along cylinder for subdivision
boom1.boom = obj_cyl(Vs,boom1.wb,boom1.Rb,boom1.b0,boom1.b1,boom1.bshape,boom1.dLb);

% Define a boom at s/c potential:
boom2.Rb = 2; % Boom radius [cm]
boom2.Lb = 200; % Boom length [cm]
boom2.b0 = [0.*a 0.45*b -0.505*c]; 
boom2.b1 = boom2.b0 + [0 0 -boom2.Lb]; % Boom ends [cm]
boom2.wb = 3; % Method for assigning field points, see field_points.m
boom2.bshape = 2; % Cylinder cross section (2 = square, 3 = hexagon etc)
boom2.dLb = 20; % [cm] unit length along cylinder for subdivision
boom2.boom = obj_cyl(Vs,boom2.wb,boom2.Rb,boom2.b0,boom2.b1,boom2.bshape,boom2.dLb);

% Define stub at probe potential:
stub1.Rstub = 1;
stub1.Lstub = 25;
stub1.s0 = boom1.b1 + [0 0 0.5]; % Inner end, just outside boom end
stub1.s1 = stub1.s0 + [0 0 stub1.Lstub]; % Outer end
stub1.ws = 3;
stub1.stubshape = 3;
stub1.dLstub = 5;
stub1.stub = obj_cyl(Vp,stub1.ws,stub1.Rstub,stub1.s0,stub1.s1,stub1.stubshape,stub1.dLstub);

% Define stub at probe potential:
stub2.Rstub = 1;
stub2.Lstub = 25;
stub2.s0 = boom2.b1 + [0 0 -0.5]; % Inner end, just outside boom end
stub2.s1 = stub2.s0 + [0 0 -stub2.Lstub]; % Outer end
stub2.ws = 3;
stub2.stubshape = 3;
stub2.dLstub = 5;
stub2.stub = obj_cyl(Vp,stub2.ws,stub2.Rstub,stub2.s0,stub2.s1,stub2.stubshape,stub2.dLstub);

% % Define stub at probe potential:
% Rstub = 1;
% Lstub = 25;
% s0 = b1 + [0 0 0.5]; % Inner end, just outside boom end
% s1 = s0 + [0 0 Lstub]; % Outer end
% ws = 3;
% stubshape = 3;
% dLstub = 5;
% stub = obj_cyl(Vp,ws,Rstub,s0,s1,stubshape,dLstub);

% Define spherical probe:
sph1.Rsph = 4; % Sphere radius [cm]
sph1.idiv = 3; % Icosahedron edge length divider (integer)
sph1.wsph = 3; % Parameter controlling field point generation, see 
          % field_points.m
sph1.sph = obj_sphere(Vp,sph1.wsph,sph1.Rsph,sph1.idiv);

% Move sphere to just outside outer end of stub:
sph1.dsph = stub1.s1 + [0 0 1.05*sph1.Rsph];
sph1.sph.vp = sph1.sph.vp + sph1.dsph;
sph1.sph.fp = sph1.sph.fp + sph1.dsph;
sph1.sph.tcom = sph1.sph.tcom + sph1.dsph;

% Define spherical probe:
sph2.Rsph = 4; % Sphere radius [cm]
sph2.idiv = 3; % Icosahedron edge length divider (integer)
sph2.wsph = 3; % Parameter controlling field point generation, see 
          % field_points.m
sph2.sph = obj_sphere(Vp,sph2.wsph,sph2.Rsph,sph2.idiv);

% Move sphere to just outside outer end of stub:
sph2.dsph = stub2.s1 + [0 0 -1.05*sph2.Rsph];
sph2.sph.vp = sph2.sph.vp + sph2.dsph;
sph2.sph.fp = sph2.sph.fp + sph2.dsph;
sph2.sph.tcom = sph2.sph.tcom + sph2.dsph;


% Merge the objects:
m = merge_obj(sc,boom1.boom);
m = merge_obj(m,stub1.stub);
m = merge_obj(m,sph1.sph);
m = merge_obj(m,boom2.boom);
m = merge_obj(m,stub2.stub);
m = merge_obj(m,sph2.sph);
m.parts = 7; % Number of objects merged
m.part(1) = sc; % List all the parts
m.part(2) = boom1.boom;
m.part(3) = stub1.stub;
m.part(4) = sph1.sph;
m.part(5) = boom2.boom;
m.part(6) = stub2.stub;
m.part(7) = sph2.sph;

% For later use, the area of each triangle is half the cross product of 
% two arbitrary side vectors emanating from the same corner:
S = vecnorm(cross((m.vp(m.t(:,2),:)-m.vp(m.t(:,1),:)) , (m.vp(m.t(:,3),:)-m.vp(m.t(:,1),:))),2,2)/2;

% Compute the centroid of each triangular surface element:
CoM = (m.vp(m.t(:,1),:) + m.vp(m.t(:,2),:) + m.vp(m.t(:,3),:)) / 3;

% Show the hull with centroids and field points marked:
figure(2)
trisurf(m.t,m.vp(:,1),m.vp(:,2),m.vp(:,3), 'FaceColor', 'cyan');
axis('equal');
xlabel('X [cm];')
ylabel('Y [cm];')
zlabel('Z [cm];')
hold on;
plot3(CoM(:,1),CoM(:,2),CoM(:,3),'r.')
plot3(m.fp(:,1),m.fp(:,2),m.fp(:,3),'b.');
hold off;

% Solve for the triangle charges:
m.Q = bvsolve(m);

% Colour code each triangle by its charge:
if(exist('fig3'))
    clf(fig3);
end
fig3 = figure(3);
% Rescale to surface charge density (or, rather, by Gauss's law, the electric
% field along the normal to the surface) when plotting:
E = 100*m.Q./S; % 100 from [V/cm] -> [V/m]
patch('Faces',m.t,'Vertices',m.vp,'FaceColor','flat','CDataMapping','scaled','FaceVertexCData',E);
clim([prctile(E,5) prctile(E,95)]);
axis('equal');
view(60,30)
cb = colorbar;
cb.Label.String = 'Surface normal E-field [V/m]';
%cb.Limits = [-0.1 0.2];
xlabel('X [cm]');
ylabel('Y [cm]');
zlabel('Z [cm]');
grid on;

% Finally, show potential in some 2D cuts:
% Plot a potential cut through the probe center, normal to the z-axis:
figure(5);
show_pot2d(m,[0 0 1],dsph,2,[-300 200],[-350 250], ...
    [min(Vp,Vs) max(Vp,Vs)],[min(Vp,Vs):max(Vp,Vs)]);
%
% Plot a potential cut through the probe center, normal to the y-axis:
figure(6);
dpl = sph1.dsph;
dpl(3) = 0;
show_pot2d(m,[0 1 0],dpl,2,[-200 200],[-300 300], ...
    [min(Vp,Vs) max(Vp,Vs)],[min(Vp,Vs):max(Vp,Vs)]);
%
% Plot a potential cut through the probe center, normal to the x-axis, 
% showing all the s/c:
figure(7);
dpl = sph1.dsph;
dpl(3) = 0;
show_pot2d(m,[1 0 0],dpl,2,[-300 200],[-300 300], ...
    [min(Vp,Vs) max(Vp,Vs)],[min(Vp,Vs):max(Vp,Vs)]);
%
% Zoom in around the probe:
figure(8);
show_pot2d(m,[1 0 0],dsph,0.2,[-50 50],[-50 50], ...
    [min(Vp,Vs) max(Vp,Vs)],[min(Vp,Vs):max(Vp,Vs)]);
