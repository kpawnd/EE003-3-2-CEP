function pi_study
base=fileparts(mfilename('fullpath'));
cfg=[7.3e9 5.8e7;4.6e9 5.2e7];
dt=0.00005; t=(0:dt:2.5)'; tol=0.02*2.22625092796448;
tau=0.010; limit=1.8e6;
initial=[2*0.70*30*1.2e7-5.8e7,30^2*1.2e7-7.3e9];
F=pulse(t,0.7,0.020); candidates=[];
for P=(400:50:950)*1e6
    for I=(2:2:18)*1e9
        test=zeros(2,4);
        for j=1:2
            [A,B]=mech(cfg(j,:),[P I],tau);
            pp=eig(A); test(j,4)=max(real(pp));
            if test(j,4)>=0, test(j,1:3)=inf; continue;end
            z=lsim(ss(A,B,eye(5),zeros(5,1)),F,t,zeros(5,1),'foh');
            v=1000*z(:,4);
            test(j,1:3)=[max(abs(v)) settle(v,t,tol) max(abs(P*z(:,4)+I*z(:,2)))/1e6];
        end
        candidates(end+1,:)=[P I max(test,[],1)];
    end
end
gridData=array2table(candidates,'VariableNames',{'Kp','Ki','WorstPPV','WorstTs','WorstCommandMN','MaxRealPole'});
gridData.Accepted=gridData.MaxRealPole<0 & gridData.WorstTs<=0.125 & gridData.WorstCommandMN<=1.70;
writetable(gridData,fullfile(base,'gain_search.csv'))
best=sortrows(gridData(gridData.Accepted,:),{'WorstPPV','WorstTs'});
assert(~isempty(best)); tune=[best.Kp(1) best.Ki(1)];
fprintf('%d of %d pairs accepted. Best candidates:\n',height(best),height(gridData))
disp(best(1:min(4,height(best)),:))
gains=[0 0;initial;tune]; modeNames=["Off","Initial PI","Tuned PI"];
labels=["Normal","Softer"];rows=table; traces=struct([]); poles=table;
for j=1:2
    for g=1:3
        [A,~]=mech(cfg(j,:),gains(g,:),tau); ev=eig(A);
        poles=[poles;table(repmat(labels(j),5,1),repmat(modeNames(g),5,1),real(ev),imag(ev), ...
            'VariableNames',{'Soil','Method','Real','Imaginary'})];
    end
end
writetable(poles,fullfile(base,'poles.csv'))
cases=[.70 .020 tau;.20 .020 tau;.70 .010 tau;.70 .020 .020];
n=0;
for r=1:size(cases,1)
    for j=1:2
        for g=1:3
            if (r>1 && g==2) || (r==4 && g==1), continue;end
            n=n+1;
            h=cases(r,1); T=cases(r,2); ta=cases(r,3); G=gains(g,:);
            F=pulse(t,h,T);
            [A,B]=mech(cfg(j,:),G,ta);
            z=solve4(A,B,G,ta,limit,F,dt);v=z(:,4)*1000; y=z(:,2)*1000;
            u=-G(1)*z(:,4)-G(2)*z(:,2); a=z(:,5);
            [peak,idx]=max(abs(v));ts=settle(v,t,tol);
            traces(n).v=v;traces(n).y=y;traces(n).a=a;traces(n).u=u;
            R=table(n,labels(j),modeNames(g),h,T,ta,G(1),G(2),peak,t(idx),ts,max(abs(y)), ...
                max(abs(u))/1e6,max(abs(a))/1e6,sum(abs(u)>limit)*dt,max(real(eig(A))),...
                'VariableNames',{'ID','Soil','Method','Drop_m','Contact_s','Lag_s','Kp','Ki','PPV_mm_s',...
                'PeakTime_s','Settle_s','PeakY_mm','Command_MN','Applied_MN','Clipped_s','MaxRealPole'});
            rows=[rows;R];
        end
    end
end
assert(abs(rows.PPV_mm_s(1)-2.22625093)<1e-6 && abs(rows.Settle_s(1)-1.5665)<dt)
assert(max(rows.Clipped_s(1:6))==0 && all(rows.MaxRealPole<0))
writetable(rows,fullfile(base,'matlab_results.csv'))
disp(rows(:,{'ID','Soil','Method','Drop_m','Contact_s','Lag_s','PPV_mm_s','Settle_s','PeakY_mm','Command_MN','Applied_MN','Clipped_s'}))
save(fullfile(base,'reference.mat'),'rows','traces','cfg','t','tol','limit','initial','tune')
fig=figure('Color','white','Theme','light','Position',[30 50 970 510]);
tile=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
clr=[.68 .22 .10;.15 .35 .7;.0 .43 .32];
for k=1:4
    ax=nexttile; hold(ax,'on'); j=1+mod(k-1,2);
    for g=1:3
        ix=3*(j-1)+g; plot(t,traces(ix).v,'LineWidth',1.6,'Color',clr(g,:))
    end
    grid on;set(ax,'FontSize',11);ylabel('Velocity (mm/s)');xlabel('Time (s)')
    if k<=2
        xlim([0 .10]);ylim([-1.4 2.5]);title(labels(j)+" soil, first 100 ms")
    else
        xlim([0 2]);ylim([-2 2.5]);title(labels(j)+" soil, decay")
        yline(tol,':');yline(-tol,':')
    end
end
lg=legend('Uncontrolled','Initial PI','Tuned PI','Orientation','horizontal','Box','off');lg.Layout.Tile='south';
exportgraphics(fig,fullfile(base,'response.png'),'Resolution',165)
end

function [A,B]=mech(cfg,G,ta)
m1=2e3;m2=1.2e7;k=6.8e8;c=5.6e5;
A=[0 0 1 0 0;0 0 0 1 0;[-k k -c c 0]/m1;[k -k-cfg(1) c -c-cfg(2) 1]/m2; ...
    [0 -G(2) 0 -G(1) -1]/ta];
B=[0;0;1/m1;0;0];
end
function F=pulse(t,h,T)
J=7500*sqrt(2*9.81*h); F=zeros(size(t));ind=t<T;
F(ind)=pi*J/(2*T)*sin(pi*t(ind)/T);
end
function val=settle(v,t,tol)
i=find(abs(v)>tol,1,'last');val=inf;
if isempty(i),val=0;elseif i<numel(t),val=t(i+1);end
end
function z=solve4(A,B,G,ta,lim,F,dt)
A(5,[2 4])=0;
z=zeros(5,numel(F));x=zeros(5,1);
for i=1:numel(F)-1
    m=(F(i)+F(i+1))/2;
    a=rhs(A,B,x,F(i),G,ta,lim);
    b=rhs(A,B,x+dt*a/2,m,G,ta,lim);
    c=rhs(A,B,x+dt*b/2,m,G,ta,lim);
    d=rhs(A,B,x+dt*c,F(i+1),G,ta,lim);
    x=x+dt*(a+2*b+2*c+d)/6;z(:,i+1)=x;
end
z=z';
end
function r=rhs(A,B,z,F,G,ta,lim)
r=A*z+B*F;
r(5)=r(5)+max(-lim,min(lim,-G(1)*z(4)-G(2)*z(2)))/ta;
end
