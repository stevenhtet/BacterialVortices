
h = 0.5;    %distance between flat microwell surface and plane of swimmers
rwell = 20; %radius of microwell (um)
Rinv = 15^-1;       %intrinsic curvature of trajectory of top swimmer in isolation (um^-1)
Uswimmer = 20;      %intrinsic swimming speed of top swimmers (um/s)
jeffrey = 99/101;   %jeffrey shape parameter



%steric interaction parameters
nwall = 5;
nsteric = 4;
Csteric = 900;
Cwall = 10;


%initialise top swimmer positions in a square grid
gridsize = 4.5; 
x0testvec = [];
xgrid = -(rwell - 2)+gridsize/2:gridsize:(rwell - 2)-gridsize/2;
ygrid = xgrid;
for i = 1:length(xgrid)
    for j = 1:length(ygrid)
        x0 = xgrid(i);
        y0 = ygrid(j);
        if x0^2 + y0^2 <= (rwell - 2)^2
            x0testvec = [x0testvec; x0 y0]; %#ok<AGROW>
        end
    end
end
Ntop = length(x0testvec);
Xinit = [x0testvec (H - 0.5)*ones(Ntop,1)];

%top swimmers have random initial orientations
P0 = zeros(Ntop,3);
for j = 1:Ntop
        phi0 = rand*2*pi;    
        P0(j,:) = [cos(phi0) sin(phi0) 0];
end

