function verify_pi
base=fileparts(mfilename('fullpath')); name='pile_PI';
if ~isfile(fullfile(base,'reference.mat')),pi_study;end
file=fullfile(base,[name '.slx']);
if ~bdIsLoaded(name),load_system(file);end
assert(strcmpi(get_param(name,'FileName'),file),'Close the other model with the same name.')
print(['-s' name],'-dpng','-r160',fullfile(base,'simulink_pi.png'))
R=load(fullfile(base,'reference.mat'));B=R.rows;t=R.t;
assert(height(B)==16)
results=table;simV=zeros(numel(t),height(B));simF=simV;
for k=[3 1 2 4:16]
    e=B(k,:); in=Simulink.SimulationInput(name);
    if k~=3
        j=1+(e.Soil=="Softer"); times=(0:5e-5:e.Contact_s)';
        w=pi/e.Contact_s; J=7500*sqrt(2*9.81*e.Drop_m);
        force=0.5*J*w*sin(w*times);force(end)=0;
        in=in.setVariable('hammer',[times force;2.5 0],'Workspace',name);
        in=in.setVariable('k2',R.cfg(j,1),'Workspace',name);
        in=in.setVariable('c2',R.cfg(j,2),'Workspace',name);
        in=in.setVariable('Kp',e.Kp,'Workspace',name);
        in=in.setVariable('Ki',e.Ki,'Workspace',name);
        in=in.setVariable('tau',e.Lag_s,'Workspace',name);
    end
    out=sim(in);
    assert(max(abs(out.speed.Time(:)-t))<1e-10)
    v=out.speed.Data(:)*1000;y=out.position.Data(:)*1000;a=out.applied.Data(:); u=out.demand.Data(:);
    ref=R.traces(k);simV(:,k)=v;simF(:,k)=a;
    ts=t(find(abs(v)>R.tol,1,'last')+1);peak=max(abs(v));
    errV=max(abs(v-ref.v));errY=max(abs(y-ref.y));errA=max(abs(a-ref.a));errU=max(abs(u-ref.u));
    ok=errV<1e-5 && errY<1e-6 && errA<10 && errU<10 && abs(e.Settle_s-ts)<5.1e-5 ...
        && (peak<=1)==(e.PPV_mm_s<=1);
    results=[results;table(k,e.PPV_mm_s,peak,e.Settle_s,ts,max(abs(y)),max(abs(a))/1e6, ...
        errV,errY,errA,errU,ok,'VariableNames',{'ID','MATLAB_ppv','SL_ppv','MATLAB_settle','SL_settle', ...
        'SL_peak_mm','SL_applied_MN','VelocityError_mm_s','DisplacementError_mm','ForceError_N','CommandError_N','Pass'})];
    fprintf('Case %2d: PPV %.7f mm/s, settling %.5f s, max trace delta %.3g mm/s, pass=%d\n',k,peak,ts,errV,ok)
    writetable(sortrows(results,'ID'),fullfile(base,'verification.csv'))
end
assert(all(results.Pass),'See verification.csv for discrepancies.')
fprintf('All 16 passed. Max |dv| %.8g mm/s, |dy| %.8g mm, |dF| %.8g N.\n', ...
    max(results.VelocityError_mm_s),max(results.DisplacementError_mm),max(results.ForceError_N))
fig=figure('Color','white','Theme','light','Position',[30 50 970 370]);
tile=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for j=1:2
    ax=nexttile;hold on
    if j==1
        k=6;plot(t*1000,R.traces(k).v,'Color',[.12 .30 .6],'LineWidth',1.8)
        id=1:100:4001;plot(t(id)*1000,simV(id,k),'o','Color',[.74 .26 .08],'MarkerSize',5)
        xlim([0 175]);ylabel('Velocity (mm/s)');title('Softer soil, tuned PI')
        legend('MATLAB','Simulink, every 5 ms','Box','off')
    else
        k=14;plot(t*1000,R.traces(k).u/1e6,'--','Color',[.7 .26 .07],'LineWidth',1.6)
        plot(t*1000,simF(:,k)/1e6,'Color',[.02 .4 .32],'LineWidth',1.8)
        yline(-1.8,':','Command limit','LabelHorizontalAlignment','right')
        xlim([0 120]);ylim([-2.5 1.6]);ylabel('Force (MN)');title('10 ms impact, softer soil')
        legend('Requested','Applied','Box','off','Location','southeast')
    end
    xlabel('Time (ms)');grid on;ax.FontSize=12;
end
exportgraphics(fig,fullfile(base,'check.png'),'Resolution',165)
ind=1:10:numel(t);
writetable(table(t(ind),R.traces(6).v(ind),simV(ind,6),R.traces(14).u(ind),simF(ind,14), ...
    'VariableNames',{'Time_s','MATLAB_V6_mm_s','Simulink_V6_mm_s','Request14_N','Applied14_N'}), ...
    fullfile(base,'plot_samples.csv'))
end
