folder = fileparts(mfilename('fullpath'));
mdl = 'pile_uncontrolled';

m1 = 2000;   m2 = 1.2e7;
k1 = 6.8e8;  k2 = 7.3e9;
c1 = 5.6e5;  c2 = 5.8e7;
D = [m1*m2, m1*(c1+c2)+m2*c1, m1*(k1+k2)+m2*k1+c1*c2, ...
     c1*k2+c2*k1, k1*k2];
Ny = [c1 k1];
Nv = [c1 k1 0];
Gy = tf(Ny,D);
Gv = tf(Nv,D);
disp('Uncontrolled plant poles, damping ratios and natural frequencies:')
damp(Gy)

ram = 7500; height = 0.7; g = 9.81;
energy = ram*g*height;
J = ram*sqrt(2*g*height);
duration = 0.020;
dt = 5e-5;
t = (0:dt:2.5)';
F = halfSine(t,J,duration);
fprintf('Energy %.3f kJ, impulse %.3f kN s, peak force %.4f MN\n', ...
    energy/1000,trapz(t,F)/1000,max(F)/1e6)

y = 1000*lsim(Gy,F,t,'foh');
v = 1000*lsim(Gv,F,t,'foh');
[ppv,iv] = max(abs(v));
[peakY,iy] = max(abs(y));
band = 0.02*ppv;
last = find(abs(v)>band,1,'last');
assert(last < numel(t),'Increase the simulation time to capture settling.')
ts = t(last+1);
fprintf('Peak |y| %.6f mm at %.5f s. PPV %.5f mm/s at %.5f s.\n', ...
    peakY,t(iy),ppv,t(iv))
fprintf('Velocity remains within +/- %.5f mm/s from %.5f s to the end.\n',band,ts)

load_system(fullfile(folder,[mdl '.slx']))
in = Simulink.SimulationInput(mdl);
in = in.setVariable('hammer',[t F],'Workspace',mdl);
in = in.setVariable('Ny',Ny,'Workspace',mdl);
in = in.setVariable('Nv',Nv,'Workspace',mdl);
in = in.setVariable('D',D,'Workspace',mdl);
in = in.setModelParameter('StopTime',num2str(t(end)),'FixedStep',num2str(dt));
out = sim(in);
ys = out.soilY.Data(:); vs = out.soilV.Data(:);
assert(max(abs(t-out.soilV.Time(:))) < 1e-9)
fprintf('Maximum MATLAB/Simulink difference: %.3g mm, %.3g mm/s.\n', ...
    max(abs(y-ys)),max(abs(v-vs)))
assert(max(abs(y-ys)) < 1e-5 && max(abs(v-vs)) < 1e-4)

for ms = [10 20 30]
    forceTest = halfSine(t,J,ms/1000);
    ppvTest = 1000*max(abs(lsim(Gv,forceTest,t,'foh')));
    fprintf('%d ms contact: PPV %.4f mm/s\n',ms,ppvTest)
end

fig = figure('Color','white','Position',[90 60 940 680],'Theme','light');
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','loose');
title(layout,'Uncontrolled response to one hammer blow','FontSize',16)
subtitle(layout,sprintf('Assumed %.0f ms half-sine pulse   |   %.2f kN s impulse   |   no feedback', ...
    1000*duration,J/1000))
ax = nexttile(layout);
plot(1000*t,F/1e6,'LineWidth',2,'Color',[0.76 0.32 0.1])
grid on; xlim([0 1500*duration]); ylim([0 1.24*max(F)/1e6])
title('A    Applied hammer force')
xlabel('Time (ms)'); ylabel('Force (MN)')
text(duration*500,1.1*max(F)/1e6,sprintf('%.2f MN',max(F)/1e6),'HorizontalAlignment','center')
ax = nexttile(layout);
plot(t,y,'LineWidth',1.6,'Color',[.02 .43 .38])
grid on; xlim([0 2.5]); ylim([-1.10 1.34]*peakY)
title('B    Vertical soil displacement')
xlabel('Time (s)'); ylabel('Displacement (mm)')
text(0.06,peakY*1.17,sprintf('Peak  %.4f mm',peakY))
ax = nexttile(layout,[1 2]); hold(ax,'on')
patch([0 t(end) t(end) 0],[-band -band band band],[.80 .88 .93],'EdgeColor','none')
plot(t,v,'LineWidth',1.7,'Color',[.08 .3 .56])
plot(t(iv),v(iv),'o','MarkerFaceColor',[.08 .3 .56],'MarkerEdgeColor','none')
xline(ts,'--','Color',[.26 .32 .41],'LineWidth',1.1)
text(t(iv)+.04,v(iv),sprintf('PPV  %.3f mm/s',ppv))
text(ts+.04,.62*ppv,sprintf('Within 2%% of PPV\nfrom %.3f s',ts))
grid on; xlim([0 t(end)]); ylim([-1.06 1.28]*ppv)
title('C    Vertical soil velocity and settling band around zero')
xlabel('Time (s)'); ylabel('Velocity (mm/s)')
exportgraphics(fig,fullfile(folder,'uncontrolled_response.png'),'Resolution',180)
exportgraphics(layout,fullfile(folder,'uncontrolled_response.pdf'),'ContentType','vector')

function F = halfSine(t,J,T)
    F = zeros(size(t));
    hit = t <= T;
    F(hit) = (pi*J/(2*T))*sin(pi*t(hit)/T);
    assert(abs(trapz(t,F)/J-1)<1e-4,'Check sampling of hammer pulse.')
end
