clear

%make field

c0 = 1500;

cCyl = 3500;
rCyl = 60e-3;
sm = 0.2;


dx = 10e-3;

nx = 40;
ny = nx;

gx = ((1:nx)-(nx+1)/2)*dx;
gy = ((1:ny)-(ny+1)/2)*dx;

[GX, GY] = ndgrid(gx, gy);

GR = sqrt((GX+rCyl/2).^2+(GY).^2);

cMap = c0 + (cCyl-c0)*0.5*(1+cos( pi*(GR-rCyl*(1-sm/2))/(sm*rCyl) ));
cMap(GR < rCyl*(1-sm/2)) = cCyl;
cMap(GR > rCyl*(1+sm/2)) = c0;

% cMap = c0 + (cCyl-c0)*(GR / rCyl/3);



% sx = 0.05;
% sy = 0.08;
nArray = 128;
rArray = 0.08;
%rArray = 0.16;
alpha = (0:nArray-1)/nArray*2*pi;
sx = rArray*cos(alpha);
sy = rArray*sin(alpha); 

rx = sx;
ry = sy;

figure
cartimagesc(gx,gy,cMap)
axis image
colorbar
hold on
plot(sx,sy,'wx')
title('Velocity field (m/s)')

%return 
%tic
sources = [sx(1:128).', sy(1:128).'];
f = eikonalField(1./cMap, dx, [0 0], sources);
%toc
disp('Done')
% return

sn = 54;
GR = sqrt((GX-sx(sn)).^2+(GY-sy(sn)).^2);
fSyn = GR/c0;

%%
myfig = figure;
for sn = 1:nArray
    figure(myfig)
    cartimagesc(gx,gy,squeeze(f(:,:,sn)))
    axis image
    colorbar
    hold on
    plot(sx(sn),sy(sn),'wx')
    title(sprintf('Arrival time field, source %d',sn))
    drawnow
end
