function report=replay_polar(inputFile, T, wet, dry, isp, maxStep, checkFirst, window, solver)
if nargin<7, checkFirst=false; end
if nargin<8, window=Inf; end
if nargin<9, solver=@ode113; end
% Integrate physical polar states [radius, radial speed, angular momentum,
% mass fraction, time] versus longitude. Preserve the state across partitions.
s=load(inputFile);
theta=double(s.theta(:));mode=double(s.mode(:));
assert(all(mode==1) && all(diff(theta)>0));
Tsource=1.2; wetSource=2435; ispSource=3000; g0=9.80665;
initial=Tsource*wet/(wetSource*T);
rate=Tsource*s.t0/(g0*ispSource*wetSource);
power=ispSource/isp-1;
A=T*s.t0^2/(1000*wet*s.L0);c=isp*g0/(1000*s.V0);
z=[1;0;1;1;0]; n=numel(mode);
history=zeros(6,n+1);history(:,1)=[1;0;0;1;1;0];
minRadius=1;maxRadius=1;minMass=1;minMomentum=1;
opts=odeset('RelTol',2.3e-14,'AbsTol',1e-17,'MaxStep',maxStep,'Events',@extremum);
% Angular steering alone may jump even when throttle is smooth. Merge only
% adjacent intervals that have exactly identical constant steering.
constant=all(s.cr(2:end,:)==0,1)&all(s.ct(2:end,:)==0,1);
merge=constant(1:end-1)&constant(2:end)&s.cr(1,1:end-1)==s.cr(1,2:end)&s.ct(1,1:end-1)==s.ct(1,2:end);
breaks=[1;find(~merge(:))+1;n+1];
if isfinite(window)
    % Add integration breaks at existing steering knots. Rebase longitude,
    % carrying the physical state without substituting any archived state.
    extra=[];
    for b=1:numel(breaks)-1
        anchor=breaks(b);
        for k=anchor+1:breaks(b+1)-1
            if theta(k+1)-theta(anchor)>window
                extra(end+1)=k;anchor=k;
            end
        end
    end
    breaks=unique([breaks;extra(:)]);
end
extended=false; earlyPeak=1; crossings=[]; finalNominalSeconds=s.expected(6,end)*s.t0;
for arc=1:numel(breaks)-1
    first=breaks(arc);last=breaks(arc+1)-1;segment=first;
    offsets=theta-theta(first);grid=offsets(first:last+1);
    sol=solver(@rhs,[0,grid(end)],z,opts); out=deval(sol,grid);z=out(:,end);
    angles=theta(first:last+1)';cs=cos(angles);sn=sin(angles);vt=out(3,:)./out(1,:);
    history(:,first:last+1)=[out(1,:).*cs;out(1,:).*sn;out(2,:).*cs-vt.*sn;out(2,:).*sn+vt.*cs;out(4:5,:)];
    rr=sol.y(1,:);
    if isfield(sol,'ye') && ~isempty(sol.ye), rr=[rr,sol.ye(1,:)]; end
    if checkFirst, recordEvents(sol); end
    minRadius=min(minRadius,min(rr));maxRadius=max(maxRadius,max(rr));
    minMass=min(minMass,min(sol.y(4,:)));minMomentum=min(minMomentum,min(sol.y(3,:)));
end
final=history(:,end);rf=hypot(final(1),final(2));
massExpected=wet*s.expected(5,end)^(ispSource/isp);
report=struct('solver',func2str(solver),'release',version('-release'),'partitions',numel(breaks)-1,'thrust_N',T,...
 'wet_kg',wet,'dry_kg',dry,'isp_s',isp,'max_step_rad',maxStep,'terminal_radius_error_m',1000*(rf-s.R)*s.L0,...
 'C3_error_km2_s2',(final(3)^2+final(4)^2-2/rf)*s.V0^2-s.targetC3,...
 'max_node_position_error_km',max(vecnorm(history(1:2,:)-s.expected(1:2,:),2,1))*s.L0,...
 'final_velocity_error_km_s',norm(final(3:4)-s.expected(3:4,end))*s.V0,...
 'final_mass_error_kg',final(5)*wet-massExpected,'dry_margin_kg',minMass*wet-dry,...
 'time_error_s',(final(6)-s.expected(6,end))*s.t0,'peak_throttle',initial*(1-rate*final(6))^power,...
 'min_radius_km',minRadius*s.L0,'max_radius_km',maxRadius*s.L0,...
 'outward_speed_km_s',dot(final(1:2),final(3:4))/rf*s.V0);
report.passed=abs(report.terminal_radius_error_m)<100 && abs(report.C3_error_km2_s2)<1e-6 && ...
 report.max_node_position_error_km<1 && report.final_velocity_error_km_s<1e-5 && ...
 abs(report.final_mass_error_kg)<.01 && abs(report.time_error_s)<1 && report.dry_margin_kg>0 && ...
 report.peak_throttle<=1 && initial>0 && minMomentum>0 && report.outward_speed_km_s>0 && ...
 minRadius*s.L0>=6378.137-.001 && maxRadius*s.L0<=s.R*s.L0+.1;
if checkFirst
    if isempty(crossings)
        extended=true;
        sol=solver(@rhs,[grid(end),grid(end)+.0001],z,opts);
        recordEvents(sol);
    end
    assert(size(crossings,2)==1,'Expected exactly one outward SOI crossing.');
    exitState=crossings(:,1);
    exitVelocity=exitState(3)/exitState(1);
    report.early_apogee_clearance_km=(s.R-earlyPeak)*s.L0;
    report.first_exit_C3_error_km2_s2=(exitState(2)^2+exitVelocity^2-2/exitState(1))*s.V0^2-s.targetC3;
    report.first_exit_speed_km_s=sqrt(report.first_exit_C3_error_km2_s2+s.targetC3);
    report.first_exit_dry_margin_kg=wet*exitState(4)-dry;
    report.first_exit_time_days=exitState(5)*s.t0/86400;
    report.first_exit_throttle=initial*(1-rate*exitState(5))^power;
    report.first_exit_radial_km_s=exitState(2)*s.V0;
    report.passed=report.passed && report.early_apogee_clearance_km>4 && ...
        abs(report.first_exit_C3_error_km2_s2)<1e-6 && report.first_exit_dry_margin_kg>0 && ...
        report.first_exit_throttle<=1 && report.first_exit_radial_km_s>0;
end
    function recordEvents(solution)
        if ~isfield(solution,'ye') || isempty(solution.ye),return;end
        isEarly=solution.ie(:)'==1 & solution.ye(5,:)*s.t0<finalNominalSeconds-86400;
        if any(isEarly),earlyPeak=max(earlyPeak,max(solution.ye(1,isEarly)));end
        for event=find(solution.ie(:)'==2)
            candidate=solution.ye(:,event);
            if isempty(crossings) || abs(candidate(5)-crossings(5,end))*s.t0>1e-5
                crossings(:,end+1)=candidate;
            end
        end
    end
    function [v,stop,dir]=extremum(~,state)
        if checkFirst
            v=[state(2);state(1)-s.R];stop=[0;0];dir=[0;1];
        else
            v=state(2);stop=0;dir=0;
        end
    end
    function dz=rhs(phi,state)
        while segment<last && phi>=offsets(segment+1), segment=segment+1;end
        while segment>first && phi<offsets(segment), segment=segment-1;end
        q=2*(phi-offsets(segment))/(theta(segment+1)-theta(segment))-1;
        if extended, q=1; end
        b1=zeros(2,1);b2=b1;coef=[s.cr(:,segment),s.ct(:,segment)];
        for j=size(coef,1):-1:2
            b0=2*q*b1-b2+coef(j,:)';b2=b1;b1=b0;
        end
        direction=q*b1-b2+coef(1,:)';direction=direction/norm(direction);
        rr=state(1);vr=state(2);mom=state(3);dt=rr^2/mom;
        u=initial*(1-rate*state(5))^power;
        acc=A*u/state(4);
        dz=[dt*vr;mom/rr-1/mom+dt*acc*direction(1);dt*rr*acc*direction(2);-dt*A*u/c;dt];
    end
end
