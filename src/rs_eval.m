function res = rs_eval(cfg)
%RS_EVAL Кривые FER/SER для RS(n,k) над GF(q), некогерентный M=q FSK.
%
%   cfg.ch    - struct('type',...,'prm',...)  (см. rs_channels)
%   cfg.EbN0  - вектор Eb/N0, дБ
%   cfg.decs  - имена декодеров:
%       'bdd'                  - жёсткое декодирование
%       'chase2'..'chase5'     - Чейз-II / LCC с eta = 2..5 (2^eta проб)
%       'lcc2'..'lcc5'         - синонимы chase*
%       'lam1'..'lam8'         - КВ с m = min(mmax, floor(lam*Pi))
%       'learn'                - развёрнутый ASD с параметрами cfg.th
%       <любое имя>            - развёрнутый ASD с параметрами cfg.thmap.<имя>
%   cfg.th, cfg.thmap          - параметры развёрнутых декодеров
%   cfg.mmax, cfg.costMax      - ограничение кратности и стоимости
%   cfg.minFrames/maxFrames, targetErr, seed, out, tag
%
%   Все декодеры сравниваются на ОДНИХ И ТЕХ ЖЕ реализациях канала
%   (общие случайные числа), поэтому сравнение парное.

def = struct('ch', struct('type','awgn','prm',struct()), 'EbN0', 4, ...
             'n', 31, 'k', 15, 'q', 32, ...
             'decs', {{'bdd','chase3','lam3','lam4'}}, ...
             'minFrames', 200, 'maxFrames', 400, 'targetErr', 40, ...
             'seed', 7, 'mmax', 4, 'costMax', 420, 'th', [], 'thmap', [], ...
             'out', '', 'tag', '', 'quiet', false);
cfg = merge_struct(def, cfg);
if isempty(cfg.thmap), cfg.thmap = struct(); end

n = cfg.n; k = cfg.k; q = cfg.q;
L = rslib();
G = L.gf_init(q, 37);
Minv = rs_inv_eval_matrix(L, G, n, k);

res = struct();
res.EbN0 = cfg.EbN0(:)';
res.cfg   = cfg;
res.hdr   = sprintf('RS(%d,%d)/GF(%d), M=%d, канал %s', n, k, q, q, cfg.ch.type);

for dn = cfg.decs
    res.(dn{1}) = struct('fer', nan(1, numel(cfg.EbN0)), 'ser', nan(1, numel(cfg.EbN0)), ...
                         'frames', nan(1, numel(cfg.EbN0)), 'errs', nan(1, numel(cfg.EbN0)), ...
                         'cost', nan(1, numel(cfg.EbN0)), 'ms', nan(1, numel(cfg.EbN0)), ...
                         'gate', nan(1, numel(cfg.EbN0)), 'layers', nan(1, numel(cfg.EbN0)));
end

t00 = tic;
for ie = 1:numel(cfg.EbN0)
    EbN0 = cfg.EbN0(ie);
    EsN0 = 10^(EbN0/10)*log2(q)*(k/n);
    rng(cfg.seed*1000 + round(EbN0*100));

    acc = struct();
    for dn = cfg.decs
        acc.(dn{1}) = struct('eF',0,'eS',0,'nF',0,'sT',0,'sC',0,'nC',0, 'sG',0, 'sL',0);
    end
    nFtot = 0;
    while true
        Nf = min(100, cfg.maxFrames - nFtot);
        if Nf <= 0, break; end
        msg = randi(q, Nf, k) - 1;
        cw  = L.encode(G, n, k, msg);
        r2  = rs_channels(cfg.ch.type, cfg.ch.prm, cw, EsN0, q);
        PiA = pi_from_r2(r2, EsN0);
        for f = 1:Nf
            Pi  = reshape(PiA(f,:,:), n, q);
            r2f = reshape(r2(f,:,:), n, q);
            [ef, taf] = rs_feats(r2f);
            for dn = cfg.decs
                name = dn{1}; s = acc.(name);
                t1 = tic;
                [best, cst, gl, ly] = dec_one(name, L, G, n, k, Pi, cfg, ef, taf);
                dt = toc(t1);
                s.nF = s.nF + 1; s.sT = s.sT + dt;
                if ~isnan(cst), s.sC = s.sC + cst; s.nC = s.nC + 1; end
                if ~isnan(gl), s.sG = s.sG + gl; end
                if ~isnan(ly), s.sL = s.sL + ly; end
                if isempty(best)
                    s.eF = s.eF + 1; s.eS = s.eS + k;
                else
                    mh = rs_gf_matvec(G, Minv, best(1:k)');
                    if ~isequal(mh, msg(f,:))
                        s.eF = s.eF + 1;
                        s.eS = s.eS + sum(mh ~= msg(f,:));
                    end
                end
                acc.(name) = s;
            end
        end
        nFtot = acc.(cfg.decs{1}).nF;
        stop = true;
        for dn = cfg.decs
            s = acc.(dn{1});
            if s.nF < cfg.minFrames || (s.eF < cfg.targetErr && s.nF < cfg.maxFrames)
                stop = false;
            end
        end
        if ~cfg.quiet
            fprintf('  [%s] %.2f дБ: кадров %4d', cfg.tag, EbN0, nFtot);
            for dn = cfg.decs
                s = acc.(dn{1});
                fprintf(' %s=%.3f', dn{1}, s.eF/max(s.nF,1));
            end
            fprintf('\n');
        end
        if stop, break; end
    end
    for dn = cfg.decs
        name = dn{1}; s = acc.(name);
        res.(name).fer(ie)    = s.eF/max(s.nF,1);
        res.(name).ser(ie)    = s.eS/max(s.nF*k,1);
        res.(name).frames(ie) = s.nF;
        res.(name).errs(ie)   = s.eF;
        res.(name).ms(ie)     = 1000*s.sT/max(s.nF,1);
        if s.nC > 0, res.(name).cost(ie) = s.sC/s.nC; end
        if s.sG > 0, res.(name).gate(ie) = s.sG/max(s.nF,1); end
        if s.sL > 0, res.(name).layers(ie) = s.sL/max(s.nF,1); end
    end
    res.elapsed = toc(t00);
    if ~isempty(cfg.out), save(cfg.out, 'res'); end
end
res.total = toc(t00);
if ~isempty(cfg.out), save(cfg.out, 'res'); end
end

% ----------------------------------------------------------------------
function [best, cst, gl, ly] = dec_one(name, L, G, n, k, Pi, cfg, e, ta)
cst = NaN; gl = NaN; ly = NaN;
switch name
    case 'bdd'
        [~, ord] = max(Pi, [], 2);
        [best, ~] = L.bdd(G, n, k, ord' - 1);
    case {'chase2','chase3','chase4','chase5'}
        p = str2double(name(end));
        [best, ~] = L.chase(G, n, k, Pi, p);
        cst = 2^p;                      % число алгебраических попыток
    case {'lcc2','lcc3','lcc4','lcc5'}
        p = str2double(name(end));
        [best, ~] = L.chase(G, n, k, Pi, p);
        cst = 2^p;
    case {'lam1','lam2','lam3','lam4','lam5','lam6','lam8'}
        lam = str2double(name(4:end));
        M = L.kv_prop(G, Pi, lam, cfg.mmax);
        cst = sum(sum(M.*(M+1)/2));
        best = L.kv_dec_M(G, n, k, Pi, M);
    otherwise
        if strcmp(name,'learn')
            th = cfg.th;
        elseif isfield(cfg.thmap, name)
            th = cfg.thmap.(name);
        else
            error('rs_eval: неизвестный декодер "%s"', name);
        end
        if isempty(th), error('rs_eval: для "%s" не заданы параметры', name); end
        th.e  = e;
        th.ta = ta;
        [best, info] = rs_unfold(L, G, n, k, Pi, th);
        cst = info.cost;
        gl  = info.gate;
        ly  = info.layers;
end
end

function s = merge_struct(def, cfg)
s = def;
f = fieldnames(cfg);
for i = 1:numel(f)
    s.(f{i}) = cfg.(f{i});
end
end
