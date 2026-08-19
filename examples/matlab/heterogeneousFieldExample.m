% HETEROGENEOUSFIELDEXAMPLE Solve a smooth heterogeneous velocity model.

c0 = 1500;
cCyl = 3500;
rCyl = 60e-3;
smoothingFraction = 0.2;

dx = 10e-3;
nx = 40;
ny = 40;
centre = [0 0];

x = ((1:nx) - (nx+1)/2) * dx;
y = ((1:ny) - (ny+1)/2) * dx;
[X, Y] = ndgrid(x, y);

radius = hypot(X + rCyl/2, Y);
sm = smoothingFraction;
velocity = c0 + (cCyl-c0) * 0.5 .* ...
    (1 + cos(pi * (radius-rCyl*(1-sm/2)) / (sm*rCyl)));
velocity(radius < rCyl*(1-sm/2)) = cCyl;
velocity(radius > rCyl*(1+sm/2)) = c0;

nSources = 128;
arrayRadius = 0.08;
angle = (0:nSources-1).' / nSources * 2*pi;
sources = arrayRadius * [cos(angle) sin(angle)];

figure
imagesc(x, y, velocity.')
axis xy image
colorbar
hold on
plot(sources(:,1), sources(:,2), 'wx')
xlabel('x (m)')
ylabel('y (m)')
title('Velocity field (m/s)')

travelTimes = eikonal.eikonalField(1./velocity, dx, centre, sources);

sourceIndex = 54;
figure
imagesc(x, y, travelTimes(:,:,sourceIndex).')
axis xy image
colorbar
hold on
plot(sources(sourceIndex,1), sources(sourceIndex,2), 'wx')
xlabel('x (m)')
ylabel('y (m)')
title(sprintf('Arrival-time field, source %d', sourceIndex))
