function probe_nbi()
% probe_nbi.m -- когда маскирование тона окупается: зависимость от JSR
diary('probe_nbi.log'); diary on;
fprintf('СТАРТ probe_nbi %s\n', datestr(now));
mk = @(g) struct('alpha',0,'gamma',g,'beta',0,'mmax',4);
base = struct('mu',0.7,'Ts',1,'kappa',1,'costMax',5000,'ethr',Inf,'mfl',1,'kg',6);
thm = struct();
tts = [1.2 1.4 1.8];
for i = 1:numel(tts)
    nm = sprintf('t%d', round(tts(i)*10));
    thm.(nm) = base; thm.(nm).layers = mk(4); thm.(nm).tthr = tts(i);
end
thm.tInf = base; thm.tInf.layers = mk(4); thm.tInf.tthr = Inf;
dcs = {'bdd','lam4','t12','t14','t18','tInf'};

for jsr = [-9 -6 -3]
    r = rs_eval(struct('ch',struct('type','nbi','prm',struct('JSR',jsr)), ...
        'EbN0',[4 5],'decs',{dcs}, 'minFrames',200,'maxFrames',200, ...
        'targetErr',1e9,'seed',81,'tag',sprintf('jsr%d',jsr),'quiet',true, ...
        'thmap',thm,'out',sprintf('results_nbi_jsr%d.mat',abs(jsr))));
    fprintf('\nJSR=%d дБ (200 кадров)\n', jsr);
    for j = 1:numel(r.EbN0)
        fprintf('  %.1f дБ:', r.EbN0(j));
        for k = 1:numel(dcs), fprintf(' %s=%.4f', dcs{k}, r.(dcs{k}).fer(j)); end
        fprintf('\n');
    end
end
diary off;
end
