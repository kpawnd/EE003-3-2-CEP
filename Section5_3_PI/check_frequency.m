function check_frequency
root=fileparts(mfilename('fullpath')); mdl='pi_analysis_ports';
stage=tempname;mkdir(stage);file=fullfile(stage,[mdl '.slx']);
copyfile(fullfile(root,'pile_PI.slx'),file);load_system(file)
clean=onCleanup(@() finish(mdl,file,stage));
delete_line(mdl,'Hammer force/1','Hammer to velocity/1');
delete_block([mdl '/Hammer force']);
add_block('simulink/Sources/In1',[mdl '/Probe']);
add_line(mdl,'Probe/1','Hammer to velocity/1','autorouting','on');
add_block('simulink/Sinks/Out1',[mdl '/Measured velocity']);
add_line(mdl,'Ground velocity/1','Measured velocity/1','autorouting','on')
w=get_param(mdl,'ModelWorkspace');
cfg=[7.3e9 5.8e7;4.6e9 5.2e7];
m1=2000;m2=1.2e7;k=6.8e8;c=5.6e5;
f=sort(unique([logspace(log10(.3),log10(200),800) 3.93 3.12 92.81]))';
H=zeros(numel(f),2,2);Hs=H;P=cell(2);Z=P;PS=P;ZS=P;
B=[0;0;1/m1;0;0];C=[0 0 0 1 0];results=[];loci=[];sweep=[];
for j=1:2
  k2=cfg(j,1);c2=cfg(j,2);
  for g=1:2
    p=(g-1)*8e8;i=(g-1)*1.4e10;
    A=[0 0 1 0 0;0 0 0 1 0;[-k k -c c 0]/m1;[k -k-k2 c -c-c2 1]/m2;0 -100*i 0 -100*p -100];
    n=3+g;mat=ss(A(1:n,1:n),B(1:n),C(1:n),0);
    assignin(w,'k2',k2);assignin(w,'c2',c2);assignin(w,'Kp',p);assignin(w,'Ki',i);
    [a,b,cc,d]=linmod(mdl);sl=ss(a,b,cc,d);
    red=minreal(zpk(sl),1e-4);
    H(:,g,j)=squeeze(freqresp(mat,2*pi*f));Hs(:,g,j)=squeeze(freqresp(sl,2*pi*f));
    P{g,j}=pole(mat);Z{g,j}=zero(mat);PS{g,j}=pole(red);ZS{g,j}=zero(red);
    fprintf('Soil %d tuned %d\n',j,g-1);disp(red)
    disp([Z{g,j}(:)]);disp(ZS{g,j})
    ep=compare(P{g,j},PS{g,j});ez=compare(Z{g,j},ZS{g,j});
    eh=max(abs(H(:,g,j)-Hs(:,g,j))./abs(H(:,g,j)));
    results(end+1,:)=[j g-1 ep ez eh];
    for knd=1:2
      if knd==1,u=P{g,j};v=PS{g,j};else,u=Z{g,j};v=ZS{g,j};end
      for r=1:numel(u)
        [~,idx]=min(abs(v-u(r)));loci(end+1,:)=[j g-1 knd real(u(r)) imag(u(r)) real(v(idx)) imag(v(idx))];
      end
    end
    mag=@(h) 20*log10(abs(h*1e9));phase=@(h) unwrap(angle(h))*180/pi;
    sweep=[sweep;repmat([j g-1],numel(f),1) f mag(H(:,g,j)) mag(Hs(:,g,j)) phase(H(:,g,j)) phase(Hs(:,g,j))];
  end
  f0=[3.93 3.12];ix=find(f==f0(j));gain=20*log10(abs(H(ix,2,j)/H(ix,1,j)));
  fprintf('At %.2f Hz change %.4f dB.\n',f(ix),gain)
end
disp(results)
writetable(array2table(results,'VariableNames',{'Soil','PI','MaxPoleError','MaxZeroError','MaxRelativeFrequencyError'}),fullfile(root,'frequency_checks.csv'))
writetable(array2table(loci,'VariableNames',{'Soil','PI','Kind1Pole2Zero','Real','Imag','SLReal','SLImag'}),fullfile(root,'locations.csv'))
writetable(array2table(sweep,'VariableNames',{'Soil','PI','Hz','MATLAB_dB','SL_dB','MATLAB_deg','SL_deg'}),fullfile(root,'bode.csv'))
assert(all(results(:,3:4)<1e-3,'all') && max(results(:,5))<1e-6)
save(fullfile(root,'frequency.mat'),'f','H','Hs','P','Z','PS','ZS')
end
function err=compare(x,y)
if numel(x)~=numel(y),err=inf;return;end
err=max(min(abs(x(:)-y(:).'),[],2));
end
function finish(mdl,file,stage)
close_system(mdl,0);delete(file);rmdir(stage)
end
