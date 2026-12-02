function report=clock_trial(inputFile,outputFile,maxStep,solverName,rtol,chunkSpan,absoluteClock)
if nargin<3, maxStep=.05; end
if nargin<4, solverName='ode113'; end
if nargin<5, rtol=2.3e-14; end
if nargin<6, chunkSpan=2*pi; end
assert(ismember(solverName,{'ode113','ode89','ode78'}));
integrate=str2func(solverName);
% Independent physical polar states [r, vr, angular momentum, m, time].
% Global integration with no state resets; Cartesian output reconstructed.
% Control is prescribed versus polar longitude; time is integrated independently.
s=load(inputFile);theta=double(s.theta(:));mode=double(s.mode(:));n=numel(mode);
z=[1;0;1;1;0];history=zeros(6,n+1);history(:,1)=[1;0;0;1;1;0];minimumRadius=1;maximumRadius=1;minimumMass=1;minimumMomentum=1;
options=odeset('RelTol',rtol,'AbsTol',rtol/2300,'MaxStep',maxStep);
breaks=unique([1;find(diff(mode)~=0)+1;find(diff(floor(theta(1:end-1)/chunkSpan))>0)+1;n+1]);
for arc=1:numel(breaks)-1
 first=breaks(arc);last=breaks(arc+1)-1;segment=first;
 if absoluteClock, offsets=theta; else, offsets=theta-theta(first); end;localGrid=offsets(first:last+1);
 sol=integrate(@rhs,[localGrid(1),localGrid(end)],z,options);
 out=deval(sol,localGrid);z=out(:,end);
 angles=theta(first:last+1)';cs=cos(angles);sn=sin(angles);vt=out(3,:)./out(1,:);
 history(:,first:last+1)=[out(1,:).*cs;out(1,:).*sn;out(2,:).*cs-vt.*sn;out(2,:).*sn+vt.*cs;out(4:5,:)];
 rr=sol.y(1,:);minimumRadius=min(minimumRadius,min(rr));maximumRadius=max(maximumRadius,max(rr));minimumMass=min(minimumMass,min(sol.y(4,:)));minimumMomentum=min(minimumMomentum,min(sol.y(3,:)));
end
z=history(:,end);rf=hypot(z(1),z(2));C3=(z(3)^2+z(4)^2-2/rf)*s.V0^2;
positionError=vecnorm(history(1:2,:)-s.expected(1:2,:),2,1)*s.L0;
report=struct('integrationPartition','rebased_longitude_chunks','integrationMaxStep',maxStep,'integrationRelTol',rtol,'integrationAbsTol',rtol/2300,'finalRadiusErrorKm',(rf-s.R)*s.L0,'finalC3Km2S2',C3,...
 'finalC3ErrorKm2S2',C3-s.targetC3,'maximumPositionErrorKm',max(positionError),...
 'finalVelocityErrorKmS',norm(z(3:4)-s.expected(3:4,end))*s.V0,...
 'finalMassErrorKg',(z(5)-s.expected(5,end))*s.m0,...
 'finalTimeErrorSeconds',(z(6)-s.expected(6,end))*s.t0,...
 'minimumMassKg',minimumMass*s.m0,'minimumAngularMomentumNd',minimumMomentum,...
 'finalRadialVelocityKmS',dot(z(1:2),z(3:4))/rf*s.V0,...
 'minimumRadiusKm',minimumRadius*s.L0,'maximumRadiusKm',maximumRadius*s.L0,...
 'controlInterpolationError',s.controlInterpolationError,'globalStateReplayPassed',false);
report.absoluteClock=absoluteClock;report.partitionCount=numel(breaks)-1;report.nominalLongitudeChunk=chunkSpan;report.maximumLongitudeChunk=max(diff(theta(breaks)));report.integrationSolver=solverName;report.integrationCoordinates='physical_polar';
report.globalStateReplayPassed=abs(report.finalRadiusErrorKm)<.1 && ...
 abs(report.finalC3ErrorKm2S2)<1e-6 && report.maximumPositionErrorKm<1 && ...
 report.finalVelocityErrorKmS<1e-5 && abs(report.finalMassErrorKg)<.01 && ...
 abs(report.finalTimeErrorSeconds)<1 && minimumMass*s.m0>=s.dry-.01 && ...
 minimumMomentum>0 && report.finalRadialVelocityKmS>0 && ...
 minimumRadius*s.L0>=6378.137-.001 && maximumRadius*s.L0<=s.R*s.L0+.1;
fid=fopen(outputFile,'w');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));disp(report);
 function dz=rhs(localAngle,x)
  while segment<last && localAngle>=offsets(segment+1), segment=segment+1; end
  while segment>first && localAngle<offsets(segment), segment=segment-1; end
  q=2*(localAngle-offsets(segment))/(theta(segment+1)-theta(segment))-1;
  b1=zeros(2,1);b2=b1;coeff=[s.cr(:,segment),s.ct(:,segment)];
  for j=size(coeff,1):-1:2
   b0=2*q*b1-b2+coeff(j,:)';b2=b1;b1=b0;
  end
  direction=q*b1-b2+coeff(1,:)';direction=direction/norm(direction);
  rr=x(1);vr=x(2);momentum=x(3);mass=x(4);dt=rr^2/momentum;
  thrust=s.A*mode(segment)/mass;
  dz=[dt*vr;momentum/rr-1/momentum+dt*thrust*direction(1);dt*rr*thrust*direction(2);-dt*s.A*mode(segment)/s.c;dt];
 end
end
