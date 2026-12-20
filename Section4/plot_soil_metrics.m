function plot_soil_metrics(t,F,v,y,R,folder)
C=[.04 .30 .58;.79 .29 .035];ink=[.105 .18 .25];
[~,p]=max(abs(v));[~,q]=max(abs(y));[~,n]=min(v);
keep=unique([1:5:numel(t),p,q,n,find(t<=.03)']);
f=canvas(1180,850);
heading(f,'Soil velocity after one hammer blow', ...
    'Uncontrolled response   |   0.70 m drop   |   Assumed 20 ms half-sine pulse',ink)
a=axes(f,'Position',[.083 .527 .887 .36]);
decay(a,t(keep),v(keep,:),C,R,13)
b=axes(f,'Position',[.083 .127 .36 .265]);formatAxes(b,12)
title(b,'First 30 ms after impact','FontSize',15,'Color',ink)
short=t<=.03;vx=v(short,:);tx=t(short)*1000;
for j=1:2
    tmarks=[R.T10_ms(j),R.T90_ms(j),R.PeakTime_ms(j)];
    levels=R.PPV_mm_s(j)*[.1 .9 1];
    for k=1:2
        plot(b,[0 tmarks(k)],levels(k)*[1 1],':','Color',[.52 .59 .66],'LineWidth',1)
    end
    plot(b,tmarks(3)*[1 1],[0 levels(3)],':','Color',[.52 .59 .66],'LineWidth',1)
end
curves(b,tx,vx,C)
for j=1:2
    tmarks=[R.T10_ms(j),R.T90_ms(j),R.PeakTime_ms(j)];
    levels=R.PPV_mm_s(j)*[.1 .9 1];
    plot(b,tmarks,levels,'o','MarkerSize',12-3.5*j,'LineWidth',1.6,...
        'MarkerEdgeColor',C(j,:),'MarkerFaceColor',C(j,:))
end
tag(b,1.0,.46,'10%','left',ink,12)
tag(b,1.0,2.24,'90%','left',ink,12)
tag(b,mean(R.PeakTime_ms),2.53,'Peak','center',ink,12)
xlim(b,[0 30]);ylim(b,[0 2.72]);xticks(b,0:5:30);yticks(b,0:.5:2.5);
xlabel(b,'Time after impact (ms)');ylabel(b,'Velocity (mm/s)')
tab=axes(f,'Position',[.49 .101 .49 .325]);invisible(tab)
txt={'Rise time (10–90%)','Peak time','Settling time','Peak velocity','Minimum velocity','Overshoot (%)'};
val=values(R);xx=[.54 .843];row=.134;
tag(tab,.015,.925,'Velocity response','left',ink,13)
for j=1:2
    tag(tab,xx(j),.925,char(R.Condition(j)),'center',C(j,:),12.5)
end
plot(tab,[0 1],.85*[1 1],'Color',[.41 .49 .55],'LineWidth',1.1)
for i=1:6
    yy=.85-row*(i-.5);
    text(tab,.015,yy,txt{i},'Color',ink,'FontSize',12.5,'FontName','Arial')
    for j=1:2
        text(tab,xx(j),yy,val{i,j},'Color',ink,'FontSize',12.5,'HorizontalAlignment','center','FontName','Arial')
    end
    plot(tab,[0 1],(yy-.5*row)*[1 1],'Color',[.82 .86 .89])
end
foot(f,'Rise time uses 10–90% of each peak. Percentage overshoot is undefined because both curves start and end at rest.')
publishPlot(f,folder,'soil_velocity_metrics')

g=canvas(1180,1060);
heading(g,'Uncontrolled response to one hammer blow', ...
    'Normal soil and raised water table   |   0.70 m drop   |   27.79 kN·s impulse   |   20 ms half-sine pulse',ink)
a=axes(g,'Position',[.082 .660 .386 .209]);formatAxes(a,12)
plot(a,tx,F(short)/1e6,'LineWidth',2.3,'Color',[.18 .30 .36])
xlim(a,[0 30]);ylim(a,[0 2.65]);xlabel(a,'Time (ms)');ylabel(a,'Force (MN)')
text(a,10,2.4,sprintf('%.2f MN',max(F)/1e6),'HorizontalAlignment','center','FontSize',12)
title(a,'A   Hammer force in both cases','FontSize',15,'Color',ink)
b=axes(g,'Position',[.586 .660 .384 .209]);formatAxes(b,12)
lines=curves(b,t(keep),y(keep,:),C);
xlim(b,[0 2.5]);ylim(b,[-.09 .115]);xticks(b,0:.5:2.5)
xlabel(b,'Time (s)');ylabel(b,'Displacement (mm)')
title(b,'B   Vertical soil displacement','FontSize',15,'Color',ink)
legend(b,lines,cellstr(R.Condition),'Location','northeast','Box','off','FontSize',11.5)
c=axes(g,'Position',[.082 .309 .888 .238]);
decay(c,t(keep),v(keep,:),C,R,12)
title(c,'C   Vertical soil velocity','FontSize',15,'Color',ink)
tab=axes(g,'Position',[.046 .073 .924 .153]);invisible(tab)
cols=[.270 .41 .545 .717 .90];
tags={'Rise time','Peak time','Settling time','Peak velocity','Overshoot (%)'};
tag(tab,.008,.81,'Soil condition','left',ink,13)
for k=1:5,tag(tab,cols(k),.81,tags{k},'center',ink,13);end
plot(tab,[0 1],.655*[1 1],'Color',[.41 .49 .55],'LineWidth',1.1)
rows=[1 2 3 4 6];
for j=1:2
    yy=.805-.31*j;
    tag(tab,.008,yy,char(R.Condition(j)),'left',C(j,:),12.5)
    for k=1:5
        text(tab,cols(k),yy,val{rows(k),j},'FontSize',13,'HorizontalAlignment','center','Color',ink,'FontName','Arial')
    end
    plot(tab,[0 1],(yy-.155)*[1 1],'Color',[.82 .86 .89])
end
foot(g,{'Rise time is the interval from 10% to 90% of each peak velocity. The settling band is 2% of the normal peak velocity.',...
    'Percentage overshoot is undefined because both the initial and final velocities are zero.'})
publishPlot(g,folder,'figure_4_2_metrics')
end

function f=canvas(w,h)
f=figure('Color','white','Theme','light','Visible','off','Units','pixels','Position',[15 15 w h]);
end
function heading(f,ttl,sub,ink)
a=axes(f,'Position',[.02 .9 .96 .096]);invisible(a)
tag(a,.5,.705,ttl,'center',ink,19)
text(a,.5,.275,sub,'HorizontalAlignment','center','FontName','Arial','FontSize',13,'Color',[.24 .32 .39])
end
function foot(f,str)
a=axes(f,'Position',[.015 .004 .97 .063]);invisible(a)
text(a,.5,.455,str,'HorizontalAlignment','center','FontName','Arial','FontSize',12,'Color',[.22 .29 .35])
end
function invisible(a)
hold(a,'on');axis(a,[0 1 0 1]);axis(a,'off')
end
function tag(a,x,y,s,al,col,fs)
text(a,x,y,s,'HorizontalAlignment',al,'FontName','Arial','FontWeight','bold','FontSize',fs,'Color',col)
end
function A=values(R)
A=cell(6,2);
for j=1:2
    A(:,j)={sprintf('%.2f ms',R.Rise10to90_ms(j));sprintf('%.2f ms',R.PeakTime_ms(j));...
        sprintf('%.3f s',R.Settling_s(j));sprintf('%.3f mm/s',R.PPV_mm_s(j));...
        sprintf('%.3f mm/s',R.MinVelocity_mm_s(j));'Undefined'};
end
end
function lines=curves(a,t,v,C)
lines(1)=plot(a,t,v(:,1),'-','Color',C(1,:),'LineWidth',2.35);
lines(2)=plot(a,t,v(:,2),'--','Color',C(2,:),'LineWidth',2.35);
end
function decay(a,t,v,C,R,fs)
formatAxes(a,fs)
band=R.Band_mm_s(1);ts=R.Settling_s;
patch(a,[0 2.5 2.5 0],[-band -band band band],[.86 .9 .93],'EdgeColor','none')
lines=curves(a,t,v,C);
xlim(a,[0 2.5]);ylim(a,[-2.1 2.58]);xticks(a,0:.25:2.5);yticks(a,-2:1:2)
xlabel(a,'Time after impact (s)');ylabel(a,'Vertical velocity (mm/s)')
legend(a,lines,cellstr(R.Condition),'Location','northeast','Box','off','FontSize',fs,'AutoUpdate','off')
for j=1:2
    dx=-.03;al='right';if j==2,dx=.03;al='left';end
    plot(a,ts(j)*[1 1],[-.99 -band],':','Color',C(j,:),'LineWidth',1.5)
    plot(a,ts(j),-.99,'o','MarkerFaceColor',C(j,:),'MarkerEdgeColor',C(j,:),'MarkerSize',4)
    tag(a,ts(j)+dx,-.99,sprintf('Settles at %.3f s',ts(j)),al,C(j,:),fs)
end
text(a,mean(ts),-1.64,sprintf('Settling band  ±%.4f mm/s',band), ...
    'HorizontalAlignment','center','FontSize',fs,'Color',[.24 .32 .39])
end
function formatAxes(a,fs)
hold(a,'on')
set(a,'FontName','Arial','FontSize',fs,'Box','off','GridAlpha',.125,'TickDir','out',...
    'TickLength',[.004 .004],'XColor',[.20 .24 .28],'YColor',[.20 .24 .28])
grid(a,'on')
end
function publishPlot(f,folder,name)
f.Visible='on';
drawnow
savefig(f,fullfile(folder,[name '.fig']))
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',240,'Padding',16)
exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector','Padding',16)
end
