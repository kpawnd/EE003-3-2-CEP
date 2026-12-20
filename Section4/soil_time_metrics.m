function soil_time_metrics(checkSimulink)
if nargin==0, checkSimulink=true; end
folder=fileparts(mfilename('fullpath'));
mdl='pile_uncontrolled';
m1=2e3; m2=1.2e7; k1=6.8e8; c1=5.6e5;
soil=[7.3e9 5.8e7;4.6e9 5.2e7];
names=["Normal soil";"Raised water table"];
dt=5e-5; t=(0:dt:2.5)'; T=.020; J=7500*sqrt(2*9.81*.70);
F=zeros(size(t));hit=t<T;F(hit)=J*pi/(2*T)*sin(pi*t(hit)/T);
y=zeros(numel(t),2);v=y;vs=y;ys=y;
if checkSimulink
    file=fullfile(folder,[mdl '.slx']);
    if ~bdIsLoaded(mdl), load_system(file); end
    assert(strcmpi(get_param(mdl,'FileName'),file),'Another model of the same name is loaded.')
end
for j=1:2
    k2=soil(j,1);c2=soil(j,2);
    D=[m1*m2 m1*(c1+c2)+m2*c1 m1*(k1+k2)+m2*k1+c1*c2 c1*k2+c2*k1 k1*k2];
    Ny=[c1 k1];Nv=[Ny 0];
    assert(all(real(roots(D))<0),'Model must decay to rest after the pulse.')
    v(:,j)=1000*lsim(tf(Nv,D),F,t,'foh');
    y(:,j)=1000*lsim(tf(Ny,D),F,t,'foh');
    if checkSimulink
        in=Simulink.SimulationInput(mdl);
        in=in.setVariable('hammer',[t F],'Workspace',mdl);
        in=in.setVariable('Ny',Ny,'Workspace',mdl);
        in=in.setVariable('Nv',Nv,'Workspace',mdl);
        in=in.setVariable('D',D,'Workspace',mdl);
        in=in.setModelParameter('StopTime',num2str(t(end)),'FixedStep',num2str(dt));
        out=sim(in);
        assert(max(abs(out.soilV.Time(:)-t))<1e-9 && max(abs(out.soilY.Time(:)-t))<1e-9);
        vs(:,j)=out.soilV.Data(:);ys(:,j)=out.soilY.Data(:);
    end
end
band=.02*max(abs(v(:,1)));
R=measure(t,v,y,band,names);
disp(R)
fprintf('Normal / raised water table\n')
for i=2:width(R)-1
    fprintf('%s  %.9g   %.9g\n',R.Properties.VariableNames{i},R{1,i},R{2,i})
end
if checkSimulink
    S=measure(t,vs,ys,band,names);
    dev=max(abs(v-vs),[],1)';dey=max(abs(y-ys),[],1)';
    assert(max(dev)<1e-6 && max(dey)<1e-6)
    assert(all(abs(R{:,2:end-1}-S{:,2:end-1})<1e-5,'all'))
    fprintf('Simulink passed both cases. Max velocity error %.5g mm/s, displacement %.5g mm.\n',max(dev),max(dey))
    S.MaxVelocityError_mm_s=dev;S.MaxDisplacementError_mm=dey;
    writetable(S,fullfile(folder,'soil_simulink_check.csv'))
end
writetable(R,fullfile(folder,'soil_time_metrics.csv'))
plot_soil_metrics(t,F,v,y,R,folder)
end

function R=measure(t,v,y,band,names)
[ppv,idx]=max(abs(v),[],1);cross=zeros(2,2);ts=zeros(2,1);
for j=1:2
    assert(v(idx(j),j)>0)
    for k=1:2
        fractions=[.1 .9];level=fractions(k)*ppv(j);
        n=find(v(1:idx(j),j)>=level,1,'first');
        cross(j,k)=1000*interp1(v(n-1:n,j),t(n-1:n),level,'linear');
    end
    last=find(abs(v(:,j))>band,1,'last');
    assert(last<numel(t),'Extend the simulation to measure settling.')
    ts(j)=t(last+1);
end
R=table(names,ppv',cross(:,1),cross(:,2),diff(cross,1,2),1000*t(idx(:)), ...
    ts,band*ones(2,1),min(v,[],1)',max(abs(y),[],1)', ...
    repmat("Undefined (zero steady-state change)",2,1),'VariableNames', ...
    {'Condition','PPV_mm_s','T10_ms','T90_ms','Rise10to90_ms','PeakTime_ms',...
     'Settling_s','Band_mm_s','MinVelocity_mm_s','PeakDisplacement_mm','PercentOvershoot'});
end
