function run_native()
root=fileparts(mfilename('fullpath'));
folder=fullfile(root,'native-inputs');
addpath(folder); cleanup=onCleanup(@()rmpath(folder));
suite(Inf); suite(2*pi);
reports={};
for offset=[-500,-50,-5,0,5,50,500]
    for span=[Inf,2*pi]
        file=sprintf('result_%d_%g.json',offset,span);
        report=jsondecode(fileread(fullfile(folder,file)));
        report.window=span;
        reports{end+1}=report;
    end
end
fid=fopen(fullfile(root,'results','ode113-179.json'),'w');
fprintf(fid,'%s\n',jsonencode(reports)); fclose(fid);
for span=[Inf,2*pi]
    for absolute=[false,true]
        name=sprintf('clock240_%g_%d.json',span,absolute);
        clock_trial(fullfile(root,'inputs','case240.mat'),fullfile(root,'results',name),.0125,'ode113',2.3e-14,span,absolute);
    end
end
end
