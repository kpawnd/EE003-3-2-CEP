function plot_study
root=fileparts(mfilename('fullpath'));
load(fullfile(root,'responses.mat'),'Y','Ys','R','G','t')
load(fullfile(root,'frequency.mat'),'H','Hs','f','P','Z')
assert(all(R(:,end)==1) && max(abs(Y-Ys),[],'all')<1e-6)
assert(max(abs(H-Hs)./abs(H),[],'all')<1e-6)
clr=[.71 .22 .09;.13 .34 .67;.00 .42 .32]; ink=[.14 .20 .26];
soil={'Normal soil','Softer soil'};st={'Off','Initial PI','Tuned PI'};
fig=canvas(1060,460);
a=axes(fig,'Position',[.10 .18 .62 .76]);
imagesc(a,400:50:950,2:2:18,reshape(G(:,3),9,12));hold(a,'on')
set(a,'YDir','normal','XTick',400:50:950,'YTick',2:2:18,'FontSize',14,'TickLength',[0 0],'FontName','Arial')
map=interp1([0 .3 .67 1],[.93 .97 .94;.56 .81 .77;.16 .52 .64;.07 .20 .40],linspace(0,1,200));
colormap(a,map);clim(a,[1.75 2.05])
for x=425:50:925,xline(a,x,'Color',[1 1 1],'Alpha',.55);end
for y=3:2:17,yline(a,y,'Color',[1 1 1],'Alpha',.55);end
xlabel(a,'Proportional gain  K_p  (MN·s/m)');ylabel(a,'Integral gain  K_i  (GN/m)')
ok=G(:,7)==1; [~,best]=min(G(:,3)+100*(~ok));
plot(a,G(ok,1),G(ok,2),'ks','MarkerSize',16,'LineWidth',1.7)
plot(a,G(best,1),G(best,2),'kp','MarkerFaceColor',[1 .67 .12],'MarkerSize',14,'LineWidth',1.2)
cb=colorbar(a);cb.Position=[.75 .18 .022 .76];cb.FontSize=13;
cb.Ticks=1.75:.05:2.05;
a.Position=[.10 .18 .62 .76];
r=axes(fig,'Position',[.85 .12 .147 .86]);hold(r,'on');axis(r,[0 1 0 1]);axis(r,'off')
text(r,0,.88,{'Higher PPV','of the two','soils (mm/s)'},'FontWeight','bold','FontSize',14,'Color',ink)
plot(r,.08,.62,'ks','MarkerSize',14,'LineWidth',1.5)
text(r,0,.49,{'Meets all','three limits'},'FontSize',13.5,'Color',ink)
plot(r,.08,.30,'kp','MarkerSize',15,'MarkerFaceColor',[1 .67 .12])
text(r,0,.15,{'Selected pair','800 and 14'},'FontSize',13.5,'Color',ink)
output(fig,root,'04_gains')
fig=canvas(1060,415);
for j=1:2
 a=axes(fig,'Position',[.102+.479*(j-1) .19 .396 .625]);axisStyle(a)
 for g=1:3
   [~,ii]=max(abs(Y(:,g,j)));idx=unique([1:6:30001 ii]);
   ls={'-','--','-'};h(g)=plot(a,t(idx),Y(idx,g,j),'Color',clr(g,:),'LineWidth',2.35,'LineStyle',ls{g});
 end
 xlim(a,[0 1.5]);ylim(a,[-.085 .115]);xticks(a,0:.3:1.5);yticks(a,-.08:.04:.12)
 xlabel(a,'Time after impact (s)');if j==1,ylabel(a,'Displacement (mm)');end
 title(a,soil{j},'FontSize',15)
end
key(a,h,st)
output(fig,root,'05_displacement')
fig=canvas(1060,560);
for j=1:2
 for b=1:2
  a=axes(fig,'Position',[.096+.477*(j-1) .545-(b-1)*.409 .404 .31]);axisStyle(a)
  set(a,'XScale','log','XMinorTick','off','XMinorGrid','off')
  for g=[1 2]
   id=2*g-1;z=H(:,g,j);val=20*log10(abs(z*1e9));
   if b==2,val=unwrap(angle(z))*180/pi;end
   h(g)=plot(a,f,val,'Color',clr(id,:),'LineWidth',2.4);
  end
  xlim(a,[.3 200]);xticks(a,[.3 1 3 10 30 100 200])
  if b==1
   ylim(a,[-35 32]); yticks(a,-30:15:30);xticklabels(a,{});title(a,soil{j},'FontSize',15)
   if j==1,ylabel(a,'Magnitude (dB)');end
   f0=[3.93 3.12]; ix=find(f==f0(j));
   plot(a,f(ix),20*log10(1e9*abs(H(ix,1,j))),'o','Color',clr(1,:),'MarkerFaceColor',clr(1,:),'MarkerSize',5)
   text(a,6,21,sprintf('%.2f Hz',f0(j)),'Color',clr(1,:),'FontWeight','bold','FontSize',13)
  else
   ylim(a,[-225 105]);yticks(a,[-180 -90 0 90]);xlabel(a,'Frequency (Hz)')
   if j==1,ylabel(a,'Phase (degrees)');end
  end
 end
end
key(a,h(1:2),{'Off','Tuned PI'})
output(fig,root,'06_bode')
fig=canvas(1060,419);
for k=1:3
 a=axes(fig,'Position',[.093+.322*(k-1) .19 .245 .625]);axisStyle(a)
 xline(a,0,'-','Color',[.55 .59 .62]);yline(a,0,'-','Color',[.55 .59 .62])
 if k==1,xlim(a,[-1350 160]);ylim(a,[-690 690]);xticks(a,[-1200 -600 0]);yticks(a,-600:300:600)
 else,xlim(a,[-45 5]);ylim(a,[-76 76]);xticks(a,[-40 -20 0]);yticks(a,-60:30:60);end
 for j=1:2
  if k~=1 && k~=j+1,continue;end
  for g=1:2
   col=clr(2*g-1,:);sz=15-3*g;
   u=P{g,j};z=Z{g,j};
   l(2*g-1)=plot(a,real(u),imag(u),'x','MarkerSize',sz,'LineWidth',2.2,'Color',col);
   l(2*g)=plot(a,real(z),imag(z),'o','MarkerSize',sz,'LineWidth',1.9,'Color',col);
  end
 end
 ss={'Both soils, full map','Normal soil, detail','Softer soil, detail'};
 title(a,ss{k},'FontSize',14.5)
 xlabel(a,'Real part (1/s)');if k==1,ylabel(a,'Imaginary part (rad/s)');end
end
key(a,l,{'Off, poles','Off, zeros','Tuned PI, poles','Tuned PI, zeros'})
output(fig,root,'07_poles')
fig=canvas(1060,432);
for j=1:2
 a=axes(fig,'Position',[.094+.48*(j-1) .19 .405 .63]);axisStyle(a)
 yline(a,1,'--','Color',ink,'LineWidth',1.45);
 xline(a,.2,':','Color',[.35 .43 .5],'LineWidth',1.3)
 for g=1:2
   id=g*2-1;data=R(R(:,1)==2 & R(:,2)==j & R(:,6)==id,:);
   ht=linspace(.05,.70,300);pp=data(end,7)*sqrt(ht/.7);
   assert(max(abs(data(:,7)-data(end,7)*sqrt(data(:,5)/.7)))<1e-6)
   assert(all(data(:,10)<1.8))
   h(g)=plot(a,ht,pp,'Color',clr(id,:),'LineWidth',2.3);
   sl=plot(a,data(:,5),data(:,11),'o','Color',clr(id,:),'MarkerFaceColor','white','LineWidth',1.25,'MarkerSize',5);
 end
 xlim(a,[0 .72]);ylim(a,[0 2.46]);xticks(a,0:.1:.7);yticks(a,0:.5:2.5)
 title(a,soil{j},'FontSize',15);xlabel(a,'Drop height (m)');if j==1,ylabel(a,'PPV (mm/s)');end
 text(a,.695,.82,'1.00 mm/s target','Color',ink,'FontSize',12.5,'HorizontalAlignment','right')
 text(a,.215,.25,'0.20 m','Color',[.27 .34 .40],'FontSize',12)
end
dummy=plot(a,nan,nan,'o','Color',ink,'LineWidth',1.4,'MarkerSize',5);
key(a,[h(1:2) dummy],{'Off','Tuned PI','Simulink samples'})
output(fig,root,'08_drop')
end
function f=canvas(w,h)
f=figure('Color','white','Theme','light','Units','pixels','Position',[20 35 w h]);
end
function axisStyle(a)
hold(a,'on');grid(a,'on')
set(a,'Box','on','FontSize',13,'FontName','Arial','GridAlpha',.14,'XColor',[.15 .19 .24],'YColor',[.15 .19 .24])
end
function key(a,h,labels)
lg=legend(a,h,labels,'Orientation','horizontal','Location','northoutside','Box','off','FontSize',13);
lg.Units='normalized';drawnow;pos=lg.Position;lg.Position=[(1-pos(3))/2 .99-pos(4) pos(3:4)];
end
function output(f,root,name)
drawnow;savefig(f,fullfile(root,[name '.fig']))
exportgraphics(f,fullfile(root,[name '.png']),'Resolution',240,'Padding',8)
exportgraphics(f,fullfile(root,[name '.pdf']),'ContentType','vector','Padding',8)
end