function reproduce_all(mode)
%REPRODUCE_ALL Мастер-скрипт воспроизведения результатов статьи:
%   А. А. Малютин, М. Д. Портниченко, А. Н. Зюзин,
%   "Мягкое алгебраическое декодирование кодов Рида - Соломона с
%    энергетической фильтрацией кратностей в ДКМВ-модемах с M-FSK"
%
% Режимы запуска:
%   reproduce_all('tables') -- печать сводных таблиц 2-7 по предвычисленным
%                              файлам из каталога results/ (мгновенно)
%   reproduce_all('verify') -- контрольный прогон ключевых точек в реальном
%                              времени (~1-2 мин) + печать таблиц
%   reproduce_all('full')   -- полный пересчёт всех кривых и таблиц с нуля

if nargin < 1 || isempty(mode)
    mode = 'verify';
end
mode = lower(strtrim(mode));

rootDir = fileparts(mfilename('fullpath'));
addpath(fullfile(rootDir, 'src'));
addpath(fullfile(rootDir, 'experiments'));
addpath(fullfile(rootDir, 'results'));

fprintf('====================================================================\n');
fprintf(' Пакет воспроизведения: Мягкое алгебраическое декодирование кодов РС\n');
fprintf(' с энергетической фильтрацией кратностей в ДКМВ-модемах с M-FSK\n');
fprintf(' Режим запуска: %s\n', upper(mode));
fprintf('====================================================================\n\n');

switch mode
    case 'tables'
        print_saved_tables(fullfile(rootDir, 'results'));

    case 'verify'
        run_quick_verification();
        fprintf('\n');
        print_saved_tables(fullfile(rootDir, 'results'));

    case 'full'
        fprintf('Запуск полного пересчёта экспериментов...\n');
        rate_gain_check();
        run_hi();
        run_ch();
        run_fx();
        run_train3();
        run_hi19();
        run_fx19();
        run_gate19();
        run_mm('ALL');
        print_saved_tables(fullfile(rootDir, 'results'));

    otherwise
        error('reproduce_all: неизвестный режим "%s" (доступны: tables, verify, full)', mode);
end
end

% =========================================================================
function run_quick_verification()
fprintf('--- КОНТРОЛЬНЫЙ ПРОГОН В РЕАЛЬНОМ ВРЕМЕНИ (100 кадров на точку) ---\n');
nf = 100;

% 1. Сценарий C1 (АБГШ, 4.0 дБ, RS(31,15))
cfg1 = struct('n',31, 'k',15, 'q',32, ...
    'ch', struct('type','awgn','prm',struct()), ...
    'EbN0', 4.0, 'decs', {{'bdd','chase3','lam3','lam4'}}, ...
    'minFrames', nf, 'maxFrames', nf, 'targetErr', 1e9, ...
    'seed', 301, 'quiet', true, 'tag', 'C1');
r1 = rs_eval(cfg1);
fprintf('[1/3] Сценарий C1 (АБГШ, Eb/N0 = 4.0 дБ, RS(31,15), %d кадров):\n', nf);
fprintf('      BDD: FER = %.4f (%.1f мс) | Чейз-II(p=3): FER = %.4f (%.1f мс) | КВ(lam=4): FER = %.4f (%.1f мс)\n', ...
    r1.bdd.fer, r1.bdd.ms, r1.chase3.fer, r1.chase3.ms, r1.lam4.fer, r1.lam4.ms);

% 2. Сценарий C2 (Импульсная помеха p=0.20, T=10, L=1, Eb/N0 = 2.5 дБ)
ly = struct('alpha',0,'gamma',4,'beta',0,'mmax',4);
th = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000, ...
            'layers',ly,'ethr',1.15,'mfl',0,'kg',6);
cfg2 = struct('n',31, 'k',15, 'q',32, ...
    'ch', struct('type','impulsive','prm',struct('p',0.20,'T',10,'burst',1)), ...
    'EbN0', 2.5, 'decs', {{'bdd','chase3','lam4','learn'}}, ...
    'minFrames', nf, 'maxFrames', nf, 'targetErr', 1e9, ...
    'seed', 60, 'th', th, 'quiet', true, 'tag', 'C2');
r2 = rs_eval(cfg2);
fprintf('[2/3] Сценарий C2 (Импульсная помеха p=0.20, T=10, Eb/N0 = 2.5 дБ, %d кадров):\n', nf);
fprintf('      BDD: FER = %.4f | КВ без фильтра(lam=4): FER = %.4f (%.1f мс) | КВ с фильтром: FER = %.4f (%.1f мс)\n', ...
    r2.bdd.fer, r2.lam4.fer, r2.lam4.ms, r2.learn.fer, r2.learn.ms);

% 3. Сценарий C3 (Узкополосная помеха JSR=-3 дБ, Eb/N0 = 5.0 дБ, фильтр по тону)
th3 = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000, ...
             'layers',ly,'ethr',Inf,'mfl',1,'kg',6,'tthr',1.8,'tfl',1);
cfg3 = struct('n',31, 'k',15, 'q',32, ...
    'ch', struct('type','nbi','prm',struct('JSR',-3)), ...
    'EbN0', 5.0, 'decs', {{'bdd','lam4','learn'}}, ...
    'minFrames', nf, 'maxFrames', nf, 'targetErr', 1e9, ...
    'seed', 62, 'th', th3, 'quiet', true, 'tag', 'C3');
r3 = rs_eval(cfg3);
fprintf('[3/3] Сценарий C3 (Узкополосная помеха JSR = -3 дБ, Eb/N0 = 5.0 дБ, %d кадров):\n', nf);
fprintf('      BDD: FER = %.4f | КВ без фильтра(lam=4): FER = %.4f | КВ с фильтром тона: FER = %.4f\n', ...
    r3.bdd.fer, r3.lam4.fer, r3.learn.fer);
end

% =========================================================================
function print_saved_tables(resDir)
fprintf('--- СВОДКА ПРЕДВЫЧИСЛЕННЫХ РЕЗУЛЬТАТОВ ИЗ КАТАЛОГА results/ ---\n');

f_fx1 = fullfile(resDir, 'results_fx_F1.mat');
f_fx2 = fullfile(resDir, 'results_fx_F2.mat');
f_fx3 = fullfile(resDir, 'results_fx_F3.mat');
if exist(f_fx1,'file') && exist(f_fx2,'file') && exist(f_fx3,'file')
    s1 = load(f_fx1); s2 = load(f_fx2); s3 = load(f_fx3);
    fprintf('\nТаблица 3 статьи (сопоставление при равном процессорном времени, RS(31,15)):\n');
    fprintf('  %-8s | C1 (4.0 дБ) FER / мс | C2b (6.0 дБ) FER / мс | C3 (4.0 дБ) FER / мс\n', 'Декодер');
    fprintf('  ----------------------------------------------------------------------------\n');
    decs = {'bdd','lcc2','lcc3','lcc4','lcc5','lam2','lam3','lam4','lam6','ufA','ufB','ufD'};
    for i = 1:numel(decs)
        d = decs{i};
        fprintf('  %-8s |   %6.3f  / %5.1f    |   %6.3f   / %5.1f    |   %6.3f  / %5.1f\n', d, ...
            s1.res.(d).fer, s1.res.(d).ms, s2.res.(d).fer, s2.res.(d).ms, s3.res.(d).fer, s3.res.(d).ms);
    end
end

f_v1 = fullfile(resDir, 'results_val3_C2.mat');
f_v2 = fullfile(resDir, 'results_val3_C2b.mat');
if exist(f_v1,'file') && exist(f_v2,'file')
    v1 = load(f_v1); v2 = load(f_v2);
    fprintf('\nТаблица 4 статьи (энергетический фильтр кратностей, RS(31,15), 350 кадров):\n');
    fprintf('  Сценарий | Eb/N0 |   BDD  | Чейз-II | КВ l=3 | КВ l=4 | С фильтром | мс\n');
    fprintf('  -------------------------------------------------------------------------\n');
    for j = 1:numel(v1.res.EbN0)
        fprintf('  C2 (L=1) | %4.1f  | %.4f |  %.4f | %.4f | %.4f |   %.4f   | %.0f\n', ...
            v1.res.EbN0(j), v1.res.bdd.fer(j), v1.res.chase3.fer(j), ...
            v1.res.lam3.fer(j), v1.res.lam4.fer(j), v1.res.learn.fer(j), v1.res.learn.ms(j));
    end
    for j = 1:numel(v2.res.EbN0)
        fprintf('  C2b(L=4) | %4.1f  | %.4f |  %.4f | %.4f | %.4f |   %.4f   | %.0f\n', ...
            v2.res.EbN0(j), v2.res.bdd.fer(j), v2.res.chase3.fer(j), ...
            v2.res.lam3.fer(j), v2.res.lam4.fer(j), v2.res.learn.fer(j), v2.res.learn.ms(j));
    end
end

f_h19 = fullfile(resDir, 'results_hi19.mat');
if exist(f_h19,'file')
    h19 = load(f_h19);
    fprintf('\nТаблица 5 статьи (второй код RS(31,19), канал АБГШ, 500-2000 кадров):\n');
    fprintf('  Eb/N0 |  BDD  | Чейз-II | КВ l=3 | КВ l=4\n');
    fprintf('  -----------------------------------------\n');
    for j = 1:numel(h19.res.EbN0)
        fprintf('  %4.2f  | %.3f |  %.3f  |  %.3f |  %.3f\n', ...
            h19.res.EbN0(j), h19.res.bdd.fer(j), h19.res.chase3.fer(j), ...
            h19.res.lam3.fer(j), h19.res.lam4.fer(j));
    end
end

f_g19_1 = fullfile(resDir, 'results_val19_C2.mat');
f_g19_2 = fullfile(resDir, 'results_val19_C2b.mat');
if exist(f_g19_1,'file') && exist(f_g19_2,'file')
    g1 = load(f_g19_1); g2 = load(f_g19_2);
    fprintf('\nТаблица 6 статьи (энергетический фильтр, второй код RS(31,19), 350 кадров):\n');
    fprintf('  Сценарий | Eb/N0 |  BDD  | Чейз-II | КВ l=3 | КВ l=4 | С фильтром\n');
    fprintf('  -----------------------------------------------------------------\n');
    for j = 1:numel(g1.res.EbN0)
        fprintf('  C2 (L=1) | %4.2f  | %.3f |  %.3f  |  %.3f |  %.3f |   %.3f\n', ...
            g1.res.EbN0(j), g1.res.bdd.fer(j), g1.res.chase3.fer(j), ...
            g1.res.lam3.fer(j), g1.res.lam4.fer(j), g1.res.learn.fer(j));
    end
    for j = 1:numel(g2.res.EbN0)
        fprintf('  C2b(L=4) | %4.2f  | %.3f |  %.3f  |  %.3f |  %.3f |   %.3f\n', ...
            g2.res.EbN0(j), g2.res.bdd.fer(j), g2.res.chase3.fer(j), ...
            g2.res.lam3.fer(j), g2.res.lam4.fer(j), g2.res.learn.fer(j));
    end
end

f_mmA = fullfile(resDir, 'results_mm_A.mat');
if exist(f_mmA,'file')
    mA = load(f_mmA);
    if isfield(mA, 'A')
        fprintf('\nТаблица 7 статьи (робастность фильтра к рассогласованию канала, RS(31,15)):\n');
        fprintf('  Канал      | Eb/N0 |  BDD  | Чейз-II | КВ l=4 | Фильтр | l=4/Фильтр | мс\n');
        fprintf('  --------------------------------------------------------------------------\n');
        for j = 1:numel(mA.A)
            row = mA.A(j);
            [~, idx] = min(abs(row.fer_lam4 - 0.10));
            ratio = row.fer_lam4(idx) / max(row.fer_gate(idx), 1e-4);
            fprintf('  %-10s | %4.2f  | %.3f |  %.3f  |  %.3f |  %.3f |   %6.1f   | %.0f\n', ...
                row.tag, row.EbN0(idx), row.fer_bdd(idx), row.fer_chase(idx), ...
                row.fer_lam4(idx), row.fer_gate(idx), ratio, row.ms(idx));
        end
    end
end
end
