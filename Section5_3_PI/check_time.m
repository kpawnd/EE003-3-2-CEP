function check_time
root=fileparts(mfilename('fullpath')); mdl='pile_PI';file=fullfile(root,[mdl '.slx']);
load_system(file);assert(strcmpi(file,get_param(mdl,'FileName')))
cleanup=onCleanup(@() finish(mdl));
cfg=[7.3e9 5.8e7;4.6e9 5.2e7]; gain=[0 0;446 3.5;800 14];
t=(0:5e-5:2.5)';dt=t(2);band=.02*2.22625092796447;
T=.020;ti=(0:dt:T)';F0=7500*sqrt(2*9.81)*pi/(2*T)*sin(pi*ti/T);F0(end)=0;
jobs=[];
for j=1:2
 for m=1:3, jobs(end+1,:)=[1 j gain(m,:) .70 m]; end
 for m=[1 3]
   for h=[.05 .10 .15 .20 .21 .22 .25 .30 .40 .50 .60 .70]
    jobs(end+1,:)=[2 j gain(m,:) h m];
   end
 end
end
for P=400:50:950
 for I=2:2:18
  for j=1:2, jobs(end+1,:)=[3 j P I .70 0]; end
 end
end
R=zeros(size(jobs,1),19);Y=zeros(numel(t),3,2);Ys=Y;
set_param(mdl,'FastRestart','on')
for k=1:size(jobs,1)
 c=jobs(k,:);j=c(2);p=c(3)*1e6;i=c(4)*1e9;h=c(5);
 ks=cfg(j,1);cs=cfg(j,2);wave=F0*sqrt(h);
 F=zeros(size(t));F(1:numel(wave))=wave;
 [v,y,u,alpha]=rk(F,dt,ks,cs,p,i);
 in=Simulink.SimulationInput(mdl);
 vars={'hammer',[ti wave;2.5 0];'k2',ks;'c2',cs;'Kp',p;'Ki',i;'tau',.01};
 for r=1:size(vars,1),in=in.setVariable(vars{r,1},vars{r,2},'Workspace',mdl);end
 out=sim(in);vs=out.speed.Data(:)*1000;ys=out.position.Data(:)*1000;us=out.demand.Data(:)/1e6;
 assert(max(abs(out.speed.Time(:)-t))<1e-9)
 a=[max(abs(v)),max(abs(y)),settle(t,v,band),max(abs(u))];
 b=[max(abs(vs)),max(abs(ys)),settle(t,vs,band),max(abs(us))];
 dv=max(abs(v-vs));dy=max(abs(y-ys));du=max(abs(u-us));
 ok=dv<1e-6 && dy<1e-6 && du<1e-5 && abs(a(3)-b(3))<dt/2;
 R(k,:)=[c a b alpha dv dy du ok];
 if c(1)==1,Y(:,c(6),j)=y;Ys(:,c(6),j)=ys;end
 if mod(k,15)==0 || k<=3 || k==size(jobs,1)
 fprintf('Run %d of %d. PPV %.6f / %.6f, worst error %.3g mm/s\n',k,size(jobs,1),a(1),b(1),dv)
 end
 assert(ok,'Mismatch at job %d',k)
 if k==54,save(fullfile(root,'responses.mat'),'Y','Ys','t','R');end
end
A=array2table(R,'VariableNames',{'Study','Soil','P_MNs_m','I_GN_m','Drop_m','Stage','PPV','PeakY','Ts','CommandMN','SL_PPV','SL_PeakY','SL_Ts','SL_CommandMN','MaxRealPole','ErrorV','ErrorY','ErrorCommandMN','Pass'});
writetable(A,fullfile(root,'time_checks.csv'))
B=R(55:end,:);G=zeros(108,8);
for q=1:108
 d=B(2*q-1:2*q,:);m=max(d(:,7:10),[],1);s=max(d(:,11:14),[],1);
 accept=@(v) max(d(:,15))<0 && v(3)<=.125 && v(4)<=1.70;
 assert(accept(m)==accept(s))
 G(q,:)=[d(1,3:4) m(1) m(3) m(4) max(d(:,15)) accept(m) s(1)];
end
best=sortrows(G(G(:,7)==1,:),3);disp(best);assert(size(best,1)==6 && all(best(1,1:2)==[800 14]))
writetable(array2table(G,'VariableNames',{'P_MNs_m','I_GN_m','WorstPPV','WorstSettling_s','WorstDemand_MN','MaxRealPole','Accepted','SL_WorstPPV'}),fullfile(root,'gain_checks.csv'))
disp(R(R(:,1)==1,1:10))
fprintf('All %d verified. Max v, y and u errors %.3g, %.3g, %.3g\n',size(R,1),max(R(:,16:18)))
save(fullfile(root,'responses.mat'),'Y','Ys','t','R','G')
end
function val=settle(t,v,b)
n=find(abs(v)>b,1,'last');assert(n<numel(t));val=t(n+1);
end
function [v,y,u,alpha]=rk(F,dt,k2,c2,p,i)
k=6.8e8;c=5.6e5;m=1.2e7;
A=[0 0 1 0 0;0 0 0 1 0;[-k k -c c 0]/2000;[k -k-k2 c -c-c2 1]/m;0 0 0 0 -100];
B=[0;0;1/2000;0;0];C=[0 -i 0 -p 0];D=[0;0;0;0;100];alpha=max(real(eig(A+D*C)));
x=zeros(5,1);z=zeros(5,numel(F));
for n=1:numel(F)-1
 mid=(F(n)+F(n+1))/2;
 a=A*x+B*F(n)+D*max(-1.8e6,min(1.8e6,C*x)); w=x+a*dt/2;
 b=A*w+B*mid+D*max(-1.8e6,min(1.8e6,C*w)); w=x+b*dt/2;
 c=A*w+B*mid+D*max(-1.8e6,min(1.8e6,C*w)); w=x+c*dt;
 d=A*w+B*F(n+1)+D*max(-1.8e6,min(1.8e6,C*w));
 x=x+dt*(a+2*b+2*c+d)/6;z(:,n+1)=x;
end
v=z(4,:)'*1000;y=z(2,:)'*1000;u=(C*z)'/1e6;
end
function finish(mdl)
set_param(mdl,'FastRestart','off');close_system(mdl,0)
end