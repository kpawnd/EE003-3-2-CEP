function results=verify_table_531
base=fileparts(mfilename('fullpath')); mdl='pile_PI';
model=fullfile(base,[mdl '.slx']);
if ~bdIsLoaded(mdl), load_system(model); end
assert(strcmpi(get_param(mdl,'FileName'),model));
soil=[7.3e9 5.8e7;4.6e9 5.2e7]; gains=[0 0;4.46e8 3.5e9;8e8 1.4e10];
labels=["Normal";"Softer"];stages=["Off";"Initial PI";"Tuned PI"];
dt=5e-5;t=(0:dt:2.5)';T=.020;tau=.010;
F=zeros(size(t));hit=t<T;
F(hit)=7500*sqrt(2*9.81*.70)*pi/(2*T)*sin(pi*t(hit)/T);
results=table;band=.02*2.22625092796447;
for j=1:2
    for m=1:3
        k2=soil(j,1);c2=soil(j,2);kp=gains(m,1);ki=gains(m,2);
        x=zeros(5,1);v=zeros(size(t));
        rhs=@(x,f) state(x,f,k2,c2,kp,ki,tau);
        for n=1:numel(t)-1
            mid=(F(n)+F(n+1))/2;
            a=rhs(x,F(n));b=rhs(x+dt*a/2,mid);
            c=rhs(x+dt*b/2,mid);d=rhs(x+dt*c,F(n+1));
            x=x+dt*(a+2*b+2*c+d)/6;
            v(n+1)=1000*x(4);
        end
        in=Simulink.SimulationInput(mdl);
        vars={'hammer',[t F];'k2',k2;'c2',c2;'Kp',kp;'Ki',ki;'tau',tau};
        for r=1:size(vars,1)
            in=in.setVariable(vars{r,1},vars{r,2},'Workspace',mdl);
        end
        in=in.setModelParameter('StopTime','2.5','FixedStep','0.00005');
        out=sim(in);vs=1000*out.speed.Data(:);st=out.speed.Time(:);
        assert(numel(st)==numel(t) && max(abs(t-st))<1e-10);
        A=timings(t,v,band);B=timings(st,vs,band);
        err=max(abs(v-vs));
        pass=err<1e-6 && max(abs(A-B))<1e-6;
        row=table(labels(j),stages(m),A(1),B(1),A(2),B(2),A(3),B(3),A(4),B(4), ...
            A(5),B(5),A(6),B(6),err,pass,'VariableNames',{'Soil','Controller', ...
            'MATLAB_Rise_ms','Simulink_Rise_ms','MATLAB_PeakTime_ms','Simulink_PeakTime_ms', ...
            'MATLAB_PPV_mm_s','Simulink_PPV_mm_s','MATLAB_Settling_s','Simulink_Settling_s',...
            'MATLAB_T10_ms','Simulink_T10_ms','MATLAB_T90_ms','Simulink_T90_ms','MaxVelocityError_mm_s','Pass'});
        results=[results;row];
        fprintf('%s %s: rise %.8f / %.8f ms, peak %.2f / %.2f ms, error %.3g mm/s, pass %d\n',...
            labels(j),stages(m),A(1),B(1),A(2),B(2),err,pass)
    end
end
assert(height(results)==6 && all(results.Pass))
writetable(results,fullfile(base,'table_531_verified.csv'))
end

function dx=state(x,F,k2,c2,kp,ki,tau)
link=6.8e8*(x(1)-x(2))+5.6e5*(x(3)-x(4));
u=max(-1.8e6,min(1.8e6,-kp*x(4)-ki*x(2)));
dx=[x(3);x(4);(F-link)/2000;(link-k2*x(2)-c2*x(4)+x(5))/1.2e7;(u-x(5))/tau];
end

function a=timings(t,v,band)
[ppv,i]=max(abs(v));assert(v(i)>0);tc=zeros(1,2);
for k=1:2
    level=ppv*(.1+.8*(k-1));
    n=find(v(1:i)>=level,1);
    tc(k)=1000*interp1(v(n-1:n),t(n-1:n),level,'linear');
end
last=find(abs(v)>band,1,'last');
assert(last<numel(t) && tc(1)<tc(2) && tc(2)<1000*t(i))
a=[diff(tc),1000*t(i),ppv,t(last+1),tc];
end
