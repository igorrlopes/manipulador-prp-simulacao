%% SIMULACAO_MANIPULADOR_PRP
% Modelagem e simulacao completa de um manipulador PRP cilindrico:
%
%   1. validacao da cinematica direta e inversa;
%   2. modelo geometrico e espaco de trabalho;
%   3. planejamento de trajetoria por polinomio cubico;
%   4. dinamica inversa pelo algoritmo recursivo de Newton-Euler,
%      com decomposicao dos esforcos, matriz de massa e contraprova
%      das equacoes em forma fechada;
%   5. validacao pela dinamica direta (integracao de Euler);
%   6. estudo de convergencia do metodo de Euler;
%   7. efeito da duracao da trajetoria nos esforcos maximos;
%   8. potencia mecanica e energia por junta.
%
% Acompanha o artigo "Modelagem e Simulacao da Cinematica, Planejamento
% de Trajetoria e Dinamica de um Manipulador PRP".
% Autor: Igor Lourenco Lopes
%
% Coordenadas generalizadas: q = [d1; theta2; d3]
% Esforcos generalizados:    tau = [F_d1; tau_theta2; F_d3]
%
% A notacao interna do algoritmo (s, o, w, wd, ac, F, N, f, n) segue as
% equacoes do artigo. Basta executar: figuras e tabelas sao salvas na
% pasta de saida.

clear; clc; close all;

pastaSaida = 'saida_prp';
if ~exist(pastaSaida, 'dir')
    mkdir(pastaSaida);
end

par = parametrosPRP();

disp('--- Parametros do modelo ---');
disp(par);

%% 1. Validacao da cinematica direta e inversa
% Cada linha e uma configuracao articular [d1, theta2, d3].
casosTeste = [
    0.15, 0.00, 0.10;
    0.25, pi/4, 0.20;
    0.35, pi/2, 0.30;
    0.30, pi,   0.25
];

numCasos = size(casosTeste, 1);
resultados = zeros(numCasos, 10);

for k = 1:numCasos
    d1 = casosTeste(k, 1);
    theta2 = casosTeste(k, 2);
    d3 = casosTeste(k, 3);

    [~, posicaoEfetuador] = cinematicaDireta(d1, theta2, d3);

    [d1Inverso, theta2Inverso, d3Inverso] = cinematicaInversa( ...
        posicaoEfetuador(1), posicaoEfetuador(2), posicaoEfetuador(3));

    [~, posicaoReconstruida] = cinematicaDireta(d1Inverso, theta2Inverso, d3Inverso);

    erroReconstrucao = norm(posicaoEfetuador - posicaoReconstruida);

    resultados(k, :) = [d1, theta2, d3, posicaoEfetuador', ...
        d1Inverso, theta2Inverso, d3Inverso, erroReconstrucao];
end

tabelaValidacao = array2table(resultados, 'VariableNames', { ...
    'd1_m', 'theta2_rad', 'd3_m', 'px_m', 'py_m', 'pz_m', ...
    'd1_inverso_m', 'theta2_inverso_rad', 'd3_inverso_m', 'erro_reconstrucao_m'});

disp('--- Validacao da cinematica direta e inversa ---');
disp(tabelaValidacao);

writetable(tabelaValidacao, fullfile(pastaSaida, 'tabela_validacao_cinematica.csv'));

%% 2. Modelo geometrico e espaco de trabalho
limites.d1 = [0.10, 0.40];      % [m]
limites.theta2 = [-pi, pi];     % [rad]
limites.d3 = [0.10, 0.40];      % [m]

d1Exemplo = 0.32;
d3Exemplo = 0.35;
theta2Exemplo = deg2rad(45);

base = [0; 0; 0];
topoColuna = [0; 0; d1Exemplo];
efetuador = [d3Exemplo*cos(theta2Exemplo); d3Exemplo*sin(theta2Exemplo); d1Exemplo];

figure('Name', 'Modelo geometrico PRP');
plot3([base(1), topoColuna(1)], [base(2), topoColuna(2)], [base(3), topoColuna(3)], 'LineWidth', 3);
hold on;
plot3([topoColuna(1), efetuador(1)], [topoColuna(2), efetuador(2)], [topoColuna(3), efetuador(3)], 'LineWidth', 3);
scatter3([base(1), topoColuna(1), efetuador(1)], ...
    [base(2), topoColuna(2), efetuador(2)], ...
    [base(3), topoColuna(3), efetuador(3)], 45, 'filled');

arco = linspace(0, theta2Exemplo, 80);
raioArco = 0.15;
plot3(raioArco*cos(arco), raioArco*sin(arco), d1Exemplo*ones(size(arco)), '--', 'LineWidth', 1.5);

text(topoColuna(1), topoColuna(2), topoColuna(3) + 0.03, 'd_1');
text(efetuador(1)/2, efetuador(2)/2, efetuador(3) + 0.03, 'd_3');
text(raioArco*0.75, raioArco*0.25, d1Exemplo + 0.03, '\theta_2');

title('Modelo geometrico conceitual do manipulador PRP');
xlabel('x [m]');
ylabel('y [m]');
zlabel('z [m]');
grid on;
axis equal;
legend('Junta prismatica d_1', 'Junta prismatica d_3', 'Pontos de junta', ...
    'Rotacao \theta_2', 'Location', 'best');
view(45, 25);
salvarFigura(pastaSaida, 'fig01_modelo_geometrico');

angulo = linspace(limites.theta2(1), limites.theta2(2), 400);
raios = linspace(limites.d3(1), limites.d3(2), 4);

figure('Name', 'Espaco de trabalho');
hold on;
for k = 1:numel(raios)
    plot(raios(k)*cos(angulo), raios(k)*sin(angulo), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('d_3 = %.2f m', raios(k)));
end
title('Projecao horizontal do espaco de trabalho');
xlabel('p_x [m]');
ylabel('p_y [m]');
axis equal;
grid on;
legend('Location', 'best');
salvarFigura(pastaSaida, 'fig02_espaco_trabalho');

%% 3. Planejamento de trajetoria por polinomio cubico
duracao = 5.0;                          % [s]
numPontos = 500;
tempo = linspace(0, duracao, numPontos);

posicaoInicial = [0.15; 0.00; 0.10];    % [d1; theta2; d3]
posicaoFinal   = [0.35; pi/2; 0.30];

posicao = zeros(3, numPontos);
velocidade = zeros(3, numPontos);
aceleracao = zeros(3, numPontos);

for i = 1:3
    [posicao(i,:), velocidade(i,:), aceleracao(i,:)] = ...
        trajetoriaCubica(posicaoInicial(i), posicaoFinal(i), duracao, tempo);
end

dentroDosLimites = ...
    all(posicao(1,:) >= limites.d1(1) & posicao(1,:) <= limites.d1(2)) && ...
    all(posicao(2,:) >= limites.theta2(1) & posicao(2,:) <= limites.theta2(2)) && ...
    all(posicao(3,:) >= limites.d3(1) & posicao(3,:) <= limites.d3(2));

if dentroDosLimites
    disp('Trajetoria validada: todos os pontos respeitam os limites articulares.');
else
    warning('A trajetoria viola ao menos um limite articular.');
end

figure('Name', 'Posicao articular');
hPos = gobjects(1, 3);
hPos(1) = plot(tempo, posicao(1,:), 'LineWidth', 1.5); hold on;
hPos(2) = plot(tempo, posicao(2,:), 'LineWidth', 1.5);
hPos(3) = plot(tempo, posicao(3,:), 'LineWidth', 1.5);
adicionarDataTips(hPos, tempo, posicao, [1, numel(tempo)]);
title('Perfis de posicao articular');
xlabel('Tempo [s]');
ylabel('Posicao');
grid on;
legend('d_1 [m]', '\theta_2 [rad]', 'd_3 [m]', 'Location', 'best');
salvarFigura(pastaSaida, 'fig03_posicao_articular');

figure('Name', 'Velocidade articular');
plot(tempo, velocidade(1,:), 'LineWidth', 1.5); hold on;
plot(tempo, velocidade(2,:), 'LineWidth', 1.5);
plot(tempo, velocidade(3,:), 'LineWidth', 1.5);
title('Perfis de velocidade articular');
xlabel('Tempo [s]');
ylabel('Velocidade');
grid on;
legend('d_1 [m/s]', '\theta_2 [rad/s]', 'd_3 [m/s]', 'Location', 'best');
salvarFigura(pastaSaida, 'fig04_velocidade_articular');

figure('Name', 'Aceleracao articular');
plot(tempo, aceleracao(1,:), 'LineWidth', 1.5); hold on;
plot(tempo, aceleracao(2,:), 'LineWidth', 1.5);
plot(tempo, aceleracao(3,:), 'LineWidth', 1.5);
title('Perfis de aceleracao articular');
xlabel('Tempo [s]');
ylabel('Aceleracao');
grid on;
legend('d_1 [m/s^2]', '\theta_2 [rad/s^2]', 'd_3 [m/s^2]', 'Location', 'best');
salvarFigura(pastaSaida, 'fig05_aceleracao_articular');

px = posicao(3,:) .* cos(posicao(2,:));
py = posicao(3,:) .* sin(posicao(2,:));
pz = posicao(1,:);

figure('Name', 'Trajetoria cartesiana');
hTraj = plot3(px, py, pz, 'LineWidth', 2);
hold on;
scatter3(px(1), py(1), pz(1), 50, 'filled');
scatter3(px(end), py(end), pz(end), 50, 'filled');
try
    datatip(hTraj, px(1), py(1), pz(1));
    datatip(hTraj, px(end), py(end), pz(end));
catch
    % Versoes antigas do MATLAB nao possuem datatip programatico.
end
title('Trajetoria cartesiana reconstruida pela cinematica direta');
xlabel('p_x [m]');
ylabel('p_y [m]');
zlabel('p_z [m]');
grid on;
axis equal;
legend('Trajetoria do efetuador', 'Inicio', 'Fim', 'Location', 'best');
view(45, 25);
salvarFigura(pastaSaida, 'fig06_trajetoria_cartesiana');

%% 4. Dinamica inversa por Newton-Euler
% tau = M(q)*ddq + V(q,dq) + G(q) + B*dq
esforcoTotal = zeros(3, numPontos);
esforcoInercial = zeros(3, numPontos);
esforcoVelocidade = zeros(3, numPontos);
esforcoGravidade = zeros(3, numPontos);
esforcoAtrito = zeros(3, numPontos);
matrizMassa = zeros(3, 3, numPontos);
erroDecomposicao = zeros(1, numPontos);

for k = 1:numPontos
    q = posicao(:,k);
    dq = velocidade(:,k);
    ddq = aceleracao(:,k);

    esforcoRigido = newtonEuler(q, dq, ddq, par);

    esforcoGravidade(:,k) = newtonEuler(q, zeros(3,1), zeros(3,1), par);
    esforcoVelocidade(:,k) = newtonEuler(q, dq, zeros(3,1), par) - esforcoGravidade(:,k);

    M = matrizDeMassa(q, par);
    matrizMassa(:,:,k) = M;

    esforcoInercial(:,k) = M*ddq;
    esforcoAtrito(:,k) = par.B*dq;

    esforcoTotal(:,k) = esforcoRigido + esforcoAtrito(:,k);

    erroDecomposicao(k) = norm(esforcoTotal(:,k) - (esforcoInercial(:,k) + ...
        esforcoVelocidade(:,k) + esforcoGravidade(:,k) + esforcoAtrito(:,k)));
end

fprintf('Erro maximo da decomposicao dinamica: %.3e\n', max(erroDecomposicao));

% Contraprova: equacoes em forma fechada (Secao 4 do artigo) avaliadas de
% forma independente do algoritmo recursivo e comparadas com ele.
esforcoFechado = zeros(3, numPontos);
for k = 1:numPontos
    esforcoFechado(:,k) = esforcoFormaFechada(posicao(:,k), ...
        velocidade(:,k), aceleracao(:,k), par);
end
erroFormaFechada = max(max(abs(esforcoFechado - esforcoTotal)));
fprintf('Erro maximo entre forma fechada e algoritmo: %.3e\n', erroFormaFechada);

maximoAbsoluto = max(abs(esforcoTotal), [], 2);
medioAbsoluto = mean(abs(esforcoTotal), 2);
valorRMS = sqrt(mean(esforcoTotal.^2, 2));

tabelaEsforcos = table( ...
    ["F_d1 [N]"; "tau_theta2 [N.m]"; "F_d3 [N]"], ...
    maximoAbsoluto, medioAbsoluto, valorRMS, ...
    'VariableNames', {'Junta', 'MaximoAbsoluto', 'MedioAbsoluto', 'RMS'});

disp('--- Esforcos generalizados (Newton-Euler) ---');
disp(tabelaEsforcos);

writetable(tabelaEsforcos, fullfile(pastaSaida, 'tabela_esforcos_newton_euler.csv'));

tabelaParametros = table( ...
    ["m1"; "m2"; "m3"; "g"; "b1"; "b2"; "b3"], ...
    [par.m(1); par.m(2); par.m(3); par.g; par.B(1,1); par.B(2,2); par.B(3,3)], ...
    ["kg"; "kg"; "kg"; "m/s^2"; "N.s/m"; "N.m.s/rad"; "N.s/m"], ...
    'VariableNames', {'Parametro', 'Valor', 'Unidade'});

writetable(tabelaParametros, fullfile(pastaSaida, 'tabela_parametros.csv'));

rotulosEsforco = {'F_{d1} [N]', '\tau_{\theta2} [N.m]', 'F_{d3} [N]'};

figure('Name', 'Esforcos Newton-Euler');
for i = 1:3
    subplot(3, 1, i);
    hEsf = plot(tempo, esforcoTotal(i,:), 'LineWidth', 1.5);
    adicionarDataTips(hEsf, tempo, esforcoTotal(i,:), [1, numel(tempo)]);
    grid on;
    ylabel(rotulosEsforco{i});
    if i == 1
        title('Esforcos generalizados calculados por Newton-Euler');
    end
end
xlabel('Tempo [s]');
salvarFigura(pastaSaida, 'fig07_esforcos_newton_euler');

nomesJuntas = {'junta prismatica d_1', 'junta rotativa \theta_2', 'junta prismatica radial d_3'};
unidades = {'Forca [N]', 'Torque [N.m]', 'Forca [N]'};

for i = 1:3
    figure('Name', ['Decomposicao ', nomesJuntas{i}]);
    plot(tempo, esforcoInercial(i,:), 'LineWidth', 1.5); hold on;
    plot(tempo, esforcoVelocidade(i,:), 'LineWidth', 1.5);
    plot(tempo, esforcoGravidade(i,:), 'LineWidth', 1.5);
    plot(tempo, esforcoAtrito(i,:), 'LineWidth', 1.5);
    plot(tempo, esforcoTotal(i,:), '--', 'LineWidth', 1.5);
    grid on;
    title(['Decomposicao dinamica da ', nomesJuntas{i}]);
    xlabel('Tempo [s]');
    ylabel(unidades{i});
    legend('Inercial', 'Velocidade', 'Gravidade', 'Atrito', 'Total', 'Location', 'best');
    salvarFigura(pastaSaida, sprintf('fig%02d_decomposicao_junta%d', 7 + i, i));
end

rotulosMassa = {'M_{11} [kg]', 'M_{22} [kg.m^2]', 'M_{33} [kg]'};

figure('Name', 'Matriz de massa');
for i = 1:3
    subplot(3, 1, i);
    plot(tempo, squeeze(matrizMassa(i,i,:)), 'LineWidth', 1.5);
    grid on;
    ylabel(rotulosMassa{i});
    if i == 1
        title('Elementos diagonais da matriz de massa M(q)');
    end
end
xlabel('Tempo [s]');
salvarFigura(pastaSaida, 'fig11_matriz_massa');

%% 5. Validacao pela dinamica direta (integracao de Euler)
% Aplica os esforcos da dinamica inversa ao modelo e integra as equacoes
% do movimento pelo metodo de Euler explicito com passo fixo: a
% trajetoria reconstruida deve coincidir com a planejada.
esforcoInterpolado = @(t) [
    interp1(tempo, esforcoTotal(1,:), t, 'linear', 'extrap');
    interp1(tempo, esforcoTotal(2,:), t, 'linear', 'extrap');
    interp1(tempo, esforcoTotal(3,:), t, 'linear', 'extrap')
];

passo = 1e-3;                                     % [s]
tempoSimulado = (0:passo:duracao)';
estadoSimulado = zeros(numel(tempoSimulado), 6);
estadoSimulado(1, :) = [posicaoInicial', zeros(1, 3)];   % estado = [q, dq]

for k = 1:numel(tempoSimulado)-1
    derivada = dinamicaDireta(tempoSimulado(k), estadoSimulado(k, :)', esforcoInterpolado, par);
    estadoSimulado(k+1, :) = estadoSimulado(k, :) + passo*derivada';
end

posicaoSimulada = estadoSimulado(:, 1:3)';

posicaoReferencia = [
    interp1(tempo, posicao(1,:), tempoSimulado, 'linear', 'extrap')';
    interp1(tempo, posicao(2,:), tempoSimulado, 'linear', 'extrap')';
    interp1(tempo, posicao(3,:), tempoSimulado, 'linear', 'extrap')'
];

erroValidacao = max(abs(posicaoReferencia - posicaoSimulada), [], 2);

tabelaErroValidacao = table( ...
    ["d1 [m]"; "theta2 [rad]"; "d3 [m]"], ...
    erroValidacao, ...
    'VariableNames', {'Coordenada', 'ErroMaximoAbsoluto'});

disp('--- Validacao pela dinamica direta ---');
disp(tabelaErroValidacao);

writetable(tabelaErroValidacao, fullfile(pastaSaida, 'tabela_erro_validacao_dinamica_direta.csv'));

tabelaResumo = table( ...
    ["erro_decomposicao_max"; "erro_forma_fechada_max"; "passo_integracao_euler_s"], ...
    [max(erroDecomposicao); erroFormaFechada; passo], ...
    'VariableNames', {'Item', 'Valor'});

writetable(tabelaResumo, fullfile(pastaSaida, 'tabela_resumo_verificacoes.csv'));

figure('Name', 'Validacao dinamica direta');
plot(tempo, posicao(1,:), 'LineWidth', 1.5); hold on;
plot(tempoSimulado, posicaoSimulada(1,:), '--', 'LineWidth', 1.5);
plot(tempo, posicao(2,:), 'LineWidth', 1.5);
plot(tempoSimulado, posicaoSimulada(2,:), '--', 'LineWidth', 1.5);
plot(tempo, posicao(3,:), 'LineWidth', 1.5);
plot(tempoSimulado, posicaoSimulada(3,:), '--', 'LineWidth', 1.5);
grid on;
title('Validacao: esforcos da dinamica inversa aplicados na dinamica direta');
xlabel('Tempo [s]');
ylabel('Posicao');
legend( ...
    'd_1 planejado', 'd_1 simulado', ...
    '\theta_2 planejado', '\theta_2 simulado', ...
    'd_3 planejado', 'd_3 simulado', ...
    'Location', 'best');
salvarFigura(pastaSaida, 'fig12_validacao_dinamica_direta');

%% 6. Estudo de convergencia do metodo de Euler
passos = [1e-2; 5e-3; 2e-3; 1e-3; 5e-4];
erroPorPasso = zeros(numel(passos), 3);

for j = 1:numel(passos)
    hj = passos(j);
    tempoJ = (0:hj:duracao)';
    estadoJ = zeros(numel(tempoJ), 6);
    estadoJ(1, :) = [posicaoInicial', zeros(1, 3)];

    for k = 1:numel(tempoJ)-1
        derivada = dinamicaDireta(tempoJ(k), estadoJ(k, :)', esforcoInterpolado, par);
        estadoJ(k+1, :) = estadoJ(k, :) + hj*derivada';
    end

    referenciaJ = zeros(numel(tempoJ), 3);
    for i = 1:3
        referenciaJ(:, i) = trajetoriaCubica(posicaoInicial(i), posicaoFinal(i), duracao, tempoJ')';
    end

    erroPorPasso(j, :) = max(abs(referenciaJ - estadoJ(:, 1:3)), [], 1);
end

tabelaConvergencia = table(passos, erroPorPasso(:,1), erroPorPasso(:,2), erroPorPasso(:,3), ...
    'VariableNames', {'Passo_s', 'Erro_d1_m', 'Erro_theta2_rad', 'Erro_d3_m'});

disp('--- Convergencia do metodo de Euler ---');
disp(tabelaConvergencia);

writetable(tabelaConvergencia, fullfile(pastaSaida, 'tabela_convergencia_euler.csv'));

figure('Name', 'Convergencia de Euler');
loglog(passos, erroPorPasso(:,2), 'o-', 'LineWidth', 1.5); hold on;
loglog(passos, erroPorPasso(:,1), 's-', 'LineWidth', 1.5);
loglog(passos, erroPorPasso(:,3), '^-', 'LineWidth', 1.5);
loglog(passos, erroPorPasso(1,2)/passos(1)*passos, 'k--', 'LineWidth', 1);
grid on;
title('Convergencia do metodo de Euler');
xlabel('Passo de integracao h [s]');
ylabel('Erro maximo absoluto');
legend('\theta_2 [rad]', 'd_1 [m]', 'd_3 [m]', 'referencia O(h)', 'Location', 'best');
salvarFigura(pastaSaida, 'fig13_convergencia_euler');

%% 7. Efeito da duracao da trajetoria nos esforcos maximos
duracoes = [2.5; 5.0; 10.0];
esforcoMaximoPorDuracao = zeros(numel(duracoes), 3);

for j = 1:numel(duracoes)
    Tj = duracoes(j);
    tempoJ = linspace(0, Tj, numPontos);

    for k = 1:numPontos
        qJ = zeros(3, 1); dqJ = zeros(3, 1); ddqJ = zeros(3, 1);
        for i = 1:3
            [qJ(i), dqJ(i), ddqJ(i)] = ...
                trajetoriaCubica(posicaoInicial(i), posicaoFinal(i), Tj, tempoJ(k));
        end
        esforcoJ = newtonEuler(qJ, dqJ, ddqJ, par) + par.B*dqJ;
        esforcoMaximoPorDuracao(j, :) = max(esforcoMaximoPorDuracao(j, :), abs(esforcoJ)');
    end
end

tabelaDuracao = table(duracoes, esforcoMaximoPorDuracao(:,1), esforcoMaximoPorDuracao(:,2), esforcoMaximoPorDuracao(:,3), ...
    'VariableNames', {'Duracao_s', 'Max_F_d1_N', 'Max_tau_theta2_Nm', 'Max_F_d3_N'});

disp('--- Efeito da duracao da trajetoria ---');
disp(tabelaDuracao);

writetable(tabelaDuracao, fullfile(pastaSaida, 'tabela_efeito_duracao.csv'));

%% 8. Potencia mecanica e energia por junta
potencia = esforcoTotal .* velocidade;
energiaJunta = trapz(tempo, potencia, 2);
potenciaMaxima = max(abs(potencia), [], 2);

tabelaPotencia = table( ...
    ["d1"; "theta2"; "d3"], potenciaMaxima, energiaJunta, ...
    'VariableNames', {'Junta', 'PotenciaMaxAbs_W', 'Energia_J'});

disp('--- Potencia e energia por junta ---');
disp(tabelaPotencia);
fprintf('Energia total do ciclo: %.3f J\n', sum(energiaJunta));

writetable(tabelaPotencia, fullfile(pastaSaida, 'tabela_potencia_energia.csv'));

figure('Name', 'Potencia por junta');
rotulosPotencia = {'P_{d1} [W]', 'P_{\theta2} [W]', 'P_{d3} [W]'};
for i = 1:3
    subplot(3, 1, i);
    hPot = plot(tempo, potencia(i,:), 'LineWidth', 1.5);
    [~, kMax] = max(potencia(i,:));
    [~, kMin] = min(potencia(i,:));
    indicesNotaveis = unique([1, numel(tempo), kMax, kMin]);
    adicionarDataTips(hPot, tempo, potencia(i,:), indicesNotaveis);
    grid on;
    ylabel(rotulosPotencia{i});
    if i == 1
        title('Potencia mecanica instantanea por junta');
    end
end
xlabel('Tempo [s]');
salvarFigura(pastaSaida, 'fig14_potencia_por_junta');

disp(['Resultados salvos na pasta: ', pastaSaida]);

%% 9. Figuras e tabelas do artigo (pastas figures/ e tables/ do pacote)
% Regenera, integralmente em MATLAB, as figuras fig1 a fig10 e as tabelas
% CSV utilizadas pelo LaTeX do artigo, com os mesmos nomes de arquivo.
% Observacao: este arquivo usa codificacao UTF-8 (MATLAB R2021b ou mais
% recente) por causa dos rotulos acentuados das figuras do artigo.

pastaPacote  = fileparts(fileparts(mfilename('fullpath')));
pastaFiguras = fullfile(pastaPacote, 'figures');
pastaTabelas = fullfile(pastaPacote, 'tables');
if ~exist(pastaFiguras, 'dir'), mkdir(pastaFiguras); end
if ~exist(pastaTabelas, 'dir'), mkdir(pastaTabelas); end

% Paleta das figuras publicadas (tab10).
corAzul     = [0.1216 0.4667 0.7059];
corLaranja  = [1.0000 0.4980 0.0549];
corVerde    = [0.1725 0.6275 0.1725];
corVermelha = [0.8392 0.1529 0.1569];
corRoxa     = [0.5804 0.4039 0.7412];

% ---- fig1: modelo geometrico em duas vistas -----------------------------
figure('Name', 'Artigo fig1', 'Position', [60 60 1100 540], 'Color', 'w');
tiledlayout(1, 9, 'TileSpacing', 'compact', 'Padding', 'compact');

d1Ex = 0.32; d3Ex = 0.36; thetaEx = deg2rad(55);
P0 = [0; 0; 0];
P1 = [0; 0; d1Ex];
P2 = [d3Ex*cos(thetaEx); d3Ex*sin(thetaEx); d1Ex];
arco = linspace(0, thetaEx, 80);
raioArco = 0.13;

axIso = nexttile([1 5]);
hold(axIso, 'on'); grid(axIso, 'on');
plot3(axIso, [P0(1) P1(1)], [P0(2) P1(2)], [P0(3) P1(3)], ...
    'LineWidth', 4, 'Color', corAzul, 'DisplayName', 'd_1');
plot3(axIso, [P1(1) P2(1)], [P1(2) P2(2)], [P1(3) P2(3)], ...
    'LineWidth', 4, 'Color', corLaranja, 'DisplayName', 'd_3');
plot3(axIso, [P2(1) P2(1)], [P2(2) P2(2)], [0 P2(3)], ':', ...
    'LineWidth', 1.5, 'Color', corVerde, 'DisplayName', 'projeção vertical');
plot3(axIso, [0 P2(1)], [0 P2(2)], [0 0], '--', ...
    'LineWidth', 1.5, 'Color', corVermelha, 'DisplayName', 'raio no plano xy');
scatter3(axIso, [P0(1) P1(1) P2(1)], [P0(2) P1(2) P2(2)], [P0(3) P1(3) P2(3)], ...
    55, corAzul, 'filled', 'HandleVisibility', 'off');
plot3(axIso, raioArco*cos(arco), raioArco*sin(arco), zeros(size(arco)), '--', ...
    'LineWidth', 2, 'Color', corRoxa, 'DisplayName', '\theta_2');
comprEixo = 0.12;
quiver3(axIso, 0, 0, 0, comprEixo, 0, 0, 'LineWidth', 1.5, ...
    'Color', [0.3 0.3 0.3], 'MaxHeadSize', 0.5, 'HandleVisibility', 'off');
quiver3(axIso, 0, 0, 0, 0, comprEixo, 0, 'LineWidth', 1.5, ...
    'Color', [0.3 0.3 0.3], 'MaxHeadSize', 0.5, 'HandleVisibility', 'off');
quiver3(axIso, 0, 0, 0, 0, 0, comprEixo, 'LineWidth', 1.5, ...
    'Color', [0.3 0.3 0.3], 'MaxHeadSize', 0.5, 'HandleVisibility', 'off');
text(axIso, comprEixo*1.08, 0, 0, 'x');
text(axIso, 0, comprEixo*1.08, 0, 'y');
text(axIso, 0, 0, comprEixo*1.08, 'z');
text(axIso, P1(1)-0.035, P1(2)-0.035, d1Ex/2, 'd_1', 'FontSize', 12);
text(axIso, P2(1)*0.55, P2(2)*0.55, d1Ex+0.035, 'd_3', 'FontSize', 12);
text(axIso, raioArco*0.9*cos(thetaEx/2), raioArco*0.9*sin(thetaEx/2), 0.02, ...
    '\theta_2', 'FontSize', 12);
title(axIso, '(a) Vista isométrica');
xlabel(axIso, 'x [m]'); ylabel(axIso, 'y [m]'); zlabel(axIso, 'z [m]');
xlim(axIso, [-0.05 0.42]); ylim(axIso, [-0.05 0.42]); zlim(axIso, [0 0.42]);
view(axIso, 38, 24);   % equivalente a elev = 24, azim = -52 da figura original
legend(axIso, 'Location', 'northwest', 'FontSize', 8);

axTopo = nexttile([1 4]);
hold(axTopo, 'on'); grid(axTopo, 'on');
xline(axTopo, 0, 'LineWidth', 1, 'HandleVisibility', 'off');
yline(axTopo, 0, 'LineWidth', 1, 'HandleVisibility', 'off');
plot(axTopo, [0 P2(1)], [0 P2(2)], 'LineWidth', 4, 'Color', corAzul, ...
    'DisplayName', 'd_3');
scatter(axTopo, [0 P2(1)], [0 P2(2)], 55, corAzul, 'filled', ...
    'HandleVisibility', 'off');
plot(axTopo, raioArco*cos(arco), raioArco*sin(arco), '--', 'LineWidth', 2, ...
    'Color', corLaranja, 'DisplayName', '\theta_2');
circ = linspace(0, 2*pi, 200);
plot(axTopo, d3Ex*cos(circ), d3Ex*sin(circ), ':', 'LineWidth', 1, ...
    'Color', corVerde, 'DisplayName', 'circunf. d_3 const.');
text(axTopo, P2(1)*0.50, P2(2)*0.50+0.02, 'd_3', 'FontSize', 12);
text(axTopo, raioArco*1.10*cos(thetaEx/2), raioArco*1.10*sin(thetaEx/2), ...
    '\theta_2', 'FontSize', 12);
text(axTopo, 0.40, 0.00, 'x', 'FontSize', 11);
text(axTopo, 0.00, 0.40, 'y', 'FontSize', 11);
title(axTopo, '(b) Vista superior no plano xy');
xlabel(axTopo, 'p_x [m]'); ylabel(axTopo, 'p_y [m]');
xlim(axTopo, [-0.08 0.42]); ylim(axTopo, [-0.08 0.42]);
set(axTopo, 'DataAspectRatio', [1 1 1]);
legend(axTopo, 'Location', 'northwest', 'FontSize', 8);

sgtitle('Modelo geométrico do manipulador PRP', 'FontSize', 13);
salvarFiguraArtigo(pastaFiguras, 'fig1_modelo_geometrico_prp_v5');
for extensao = {'.pdf', '.png'}
    copyfile(fullfile(pastaFiguras, ['fig1_modelo_geometrico_prp_v5', extensao{1}]), ...
        fullfile(pastaFiguras, ['fig1_modelo_geometrico_prp_revisada', extensao{1}]));
end

% ---- fig2: espaco de trabalho -------------------------------------------
figure('Name', 'Artigo fig2', 'Position', [60 60 580 550], 'Color', 'w');
hold on; grid on;
raiosArtigo = [0.10, 0.20, 0.30, 0.40];
coresRaios = [corAzul; corLaranja; corVerde; corVermelha];
anguloCheio = linspace(-pi, pi, 400);
for k = 1:numel(raiosArtigo)
    plot(raiosArtigo(k)*cos(anguloCheio), raiosArtigo(k)*sin(anguloCheio), ...
        'LineWidth', 1.5, 'Color', coresRaios(k,:), ...
        'DisplayName', sprintf('d_3 = %.2f m', raiosArtigo(k)));
end
title('Projeção horizontal do espaço de trabalho');
xlabel('p_x [m]'); ylabel('p_y [m]');
axis equal; legend('Location', 'best');
salvarFiguraArtigo(pastaFiguras, 'fig2_workspace_v5');

% ---- fig3: perfis articulares -------------------------------------------
figure('Name', 'Artigo fig3', 'Position', [60 60 700 800], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
rotulosPerfis = {'d_1 [m]', '\theta_2 [rad]', 'd_3 [m]'};
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, posicao(i,:), 'Color', corAzul, 'LineWidth', 1.2, ...
        'DisplayName', 'posição');
    plot(ax, tempo, velocidade(i,:), 'Color', corLaranja, 'LineWidth', 1.2, ...
        'DisplayName', 'velocidade');
    plot(ax, tempo, aceleracao(i,:), 'Color', corVerde, 'LineWidth', 1.2, ...
        'DisplayName', 'aceleração');
    ylabel(ax, rotulosPerfis{i});
    legend(ax, 'Location', 'east');
    caixaDado(ax, tempo(1), posicao(i,1), ...
        ['(', fmtVirgula(tempo(1),1), '; ', fmtVirgula(posicao(i,1),2), ')'], ...
        'left', 0.015, 0.05);
    caixaDado(ax, tempo(end), posicao(i,end), ...
        ['(', fmtVirgula(tempo(end),1), '; ', fmtVirgula(posicao(i,end),2), ')'], ...
        'right', -0.015, -0.10);
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Perfis articulares de posição, velocidade e aceleração');
salvarFiguraArtigo(pastaFiguras, 'fig3_perfis_articulares_v5');

% ---- fig4: trajetoria cartesiana ----------------------------------------
figure('Name', 'Artigo fig4', 'Position', [60 60 650 550], 'Color', 'w');
ax = gca;
hold(ax, 'on'); grid(ax, 'on');
plot3(ax, px, py, pz, 'LineWidth', 2, 'Color', corAzul, ...
    'DisplayName', 'trajetória');
scatter3(ax, px(1), py(1), pz(1), 45, corAzul, 'filled', 'DisplayName', 'início');
scatter3(ax, px(end), py(end), pz(end), 45, corLaranja, 'filled', 'DisplayName', 'fim');
text(ax, px(1), py(1), pz(1)+0.014, ...
    ['(', fmtVirgula(px(1),2), '; ', fmtVirgula(py(1),2), '; ', fmtVirgula(pz(1),2), ')'], ...
    'FontSize', 7, 'BackgroundColor', [1 0.984 0.839], ...
    'EdgeColor', [0.35 0.35 0.35], 'Margin', 2);
text(ax, px(end), py(end), pz(end)+0.014, ...
    ['(', fmtVirgula(px(end),2), '; ', fmtVirgula(py(end),2), '; ', fmtVirgula(pz(end),2), ')'], ...
    'FontSize', 7, 'BackgroundColor', [1 0.984 0.839], ...
    'EdgeColor', [0.35 0.35 0.35], 'Margin', 2);
title(ax, 'Trajetória cartesiana reconstruída');
xlabel(ax, 'p_x [m]'); ylabel(ax, 'p_y [m]'); zlabel(ax, 'p_z [m]');
legend(ax, 'Location', 'best');
view(ax, 135, 25);   % equivalente a elev = 25, azim = 45 da figura original
salvarFiguraArtigo(pastaFiguras, 'fig4_trajetoria_cartesiana_v5');

% ---- fig5: esforcos generalizados ---------------------------------------
figure('Name', 'Artigo fig5', 'Position', [60 60 700 800], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
rotulosEsforcoArtigo = {'F_{d_1} [N]', '\tau_{\theta_2} [N.m]', 'F_{d_3} [N]'};
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, esforcoTotal(i,:), 'Color', corAzul, 'LineWidth', 1.2);
    ylabel(ax, rotulosEsforcoArtigo{i});
    caixaDado(ax, tempo(1), esforcoTotal(i,1), ...
        ['(', fmtVirgula(tempo(1),1), '; ', fmtVirgula(esforcoTotal(i,1),3), ')'], ...
        'left', 0.015, -0.06);
    caixaDado(ax, tempo(end), esforcoTotal(i,end), ...
        ['(', fmtVirgula(tempo(end),1), '; ', fmtVirgula(esforcoTotal(i,end),3), ')'], ...
        'right', -0.015, 0.06);
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Esforços generalizados por Newton-Euler');
salvarFiguraArtigo(pastaFiguras, 'fig5_esforcos_newton_euler_v5');

% ---- fig6: decomposicao dos esforcos ------------------------------------
figure('Name', 'Artigo fig6', 'Position', [60 60 700 800], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, esforcoInercial(i,:), 'Color', corAzul, ...
        'LineWidth', 1.2, 'DisplayName', 'inercial');
    plot(ax, tempo, esforcoVelocidade(i,:), 'Color', corLaranja, ...
        'LineWidth', 1.2, 'DisplayName', 'velocidade');
    plot(ax, tempo, esforcoGravidade(i,:), 'Color', corVerde, ...
        'LineWidth', 1.2, 'DisplayName', 'gravidade');
    plot(ax, tempo, esforcoAtrito(i,:), 'Color', corVermelha, ...
        'LineWidth', 1.2, 'DisplayName', 'atrito');
    plot(ax, tempo, esforcoTotal(i,:), '--', 'Color', corRoxa, ...
        'LineWidth', 1.2, 'DisplayName', 'total');
    ylabel(ax, rotulosEsforcoArtigo{i});
    legend(ax, 'Location', 'best', 'NumColumns', 2, 'FontSize', 8);
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Decomposição dos esforços dinâmicos');
salvarFiguraArtigo(pastaFiguras, 'fig6_decomposicao_newton_euler_v5');

% ---- fig7: diagonais da matriz de massa ---------------------------------
figure('Name', 'Artigo fig7', 'Position', [60 60 700 800], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
rotulosMassaArtigo = {'M_{11} [kg]', 'M_{22} [kg.m^2]', 'M_{33} [kg]'};
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, squeeze(matrizMassa(i,i,:)), 'Color', corAzul, 'LineWidth', 1.2);
    ylabel(ax, rotulosMassaArtigo{i});
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Elementos diagonais da matriz de massa obtida por Newton-Euler');
salvarFiguraArtigo(pastaFiguras, 'fig7_matriz_massa_v5');

% ---- fig8: convergencia do metodo de Euler ------------------------------
figure('Name', 'Artigo fig8', 'Position', [60 60 640 460], 'Color', 'w');
loglog(passos, erroPorPasso(:,2), 'o-', 'Color', corAzul, 'LineWidth', 1.2, ...
    'DisplayName', '\theta_2 [rad]');
hold on; grid on;
loglog(passos, erroPorPasso(:,1), 's-', 'Color', corLaranja, 'LineWidth', 1.2, ...
    'DisplayName', 'd_1 [m]');
loglog(passos, erroPorPasso(:,3), '^-', 'Color', corVerde, 'LineWidth', 1.2, ...
    'DisplayName', 'd_3 [m]');
loglog(passos, erroPorPasso(1,2)/passos(1)*passos, 'k--', 'LineWidth', 1, ...
    'DisplayName', 'referência O(h)');
xlabel('Passo de integração h [s]');
ylabel('Erro máximo absoluto');
title('Convergência do método de Euler');
legend('Location', 'best');
salvarFiguraArtigo(pastaFiguras, 'fig8_convergencia_euler_v5');

% ---- fig9: validacao pela dinamica direta -------------------------------
figure('Name', 'Artigo fig9', 'Position', [60 60 700 800], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, posicao(i,:), 'Color', corAzul, 'LineWidth', 1.2, ...
        'DisplayName', 'planejada');
    plot(ax, tempoSimulado(1:100:end), posicaoSimulada(i,1:100:end), 'o', ...
        'MarkerSize', 3.5, 'Color', corLaranja, 'DisplayName', 'simulada (Euler)');
    ylabel(ax, rotulosPerfis{i});
    legend(ax, 'Location', 'best');
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Validação pela dinâmica direta: trajetória planejada e simulada');
salvarFiguraArtigo(pastaFiguras, 'fig9_validacao_dinamica_v5');

% ---- fig10: potencia mecanica por junta ---------------------------------
figure('Name', 'Artigo fig10', 'Position', [60 60 700 860], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
rotulosPotenciaArtigo = {'P_{d_1} [W]', 'P_{\theta_2} [W]', 'P_{d_3} [W]'};
for i = 1:3
    ax = nexttile;
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tempo, potencia(i,:), 'Color', corAzul, 'LineWidth', 1.2);
    ylabel(ax, rotulosPotenciaArtigo{i});
    margemPot = 0.18*(max(potencia(i,:)) - min(potencia(i,:)) + 1e-9);
    ylim(ax, [min(potencia(i,:)) - margemPot, max(potencia(i,:)) + margemPot]);
    if max(abs(potencia(i,:))) > 0.5, casasPot = 3; else, casasPot = 4; end
    caixaDado(ax, tempo(1), potencia(i,1), ...
        ['(', fmtVirgula(tempo(1),1), '; ', fmtVirgula(potencia(i,1),casasPot), ')'], ...
        'left', 0.015, 0.05);
    caixaDado(ax, tempo(end), potencia(i,end), ...
        ['(', fmtVirgula(tempo(end),1), '; ', fmtVirgula(potencia(i,end),casasPot), ')'], ...
        'right', -0.015, 0.05);
    [~, kMax] = max(potencia(i,:));
    [~, kMin] = min(potencia(i,:));
    if kMax ~= 1 && kMax ~= numel(tempo)
        caixaDado(ax, tempo(kMax), potencia(i,kMax), ...
            ['máx (', fmtVirgula(tempo(kMax),2), '; ', fmtVirgula(potencia(i,kMax),casasPot), ')'], ...
            'center', 0, 0.09);
    end
    if kMin ~= 1 && kMin ~= numel(tempo)
        caixaDado(ax, tempo(kMin), potencia(i,kMin), ...
            ['mín (', fmtVirgula(tempo(kMin),2), '; ', fmtVirgula(potencia(i,kMin),casasPot), ')'], ...
            'center', 0, -0.12);
    end
    if i < 3, set(ax, 'XTickLabel', []); end
end
xlabel('Tempo [s]');
sgtitle('Potência mecânica instantânea por junta');
salvarFiguraArtigo(pastaFiguras, 'fig10_potencia_v5');

% ---- Tabelas CSV do artigo ----------------------------------------------
identificacao = fopen(fullfile(pastaTabelas, 'tabela_validacao_cinematica.csv'), 'w');
fprintf(identificacao, 'Caso,d1_m,theta2_rad,d3_m,px_m,py_m,pz_m,d1_inv_m,theta_inv_rad,d3_inv_m,erro_m\n');
for k = 1:numCasos
    fprintf(identificacao, '%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n', ...
        k, resultados(k,:));
end
fclose(identificacao);

deslocamentoTotal = posicaoFinal - posicaoInicial;
velocidadeMaxima = max(abs(velocidade), [], 2);
aceleracaoMaxima = max(abs(aceleracao), [], 2);
identificacao = fopen(fullfile(pastaTabelas, 'tabela_trajetoria.csv'), 'w');
fprintf(identificacao, 'Junta,Deslocamento,Velocidade_max,Aceleracao_max\n');
fprintf(identificacao, 'd1_m,%.10g,%.10g,%.10g\n', deslocamentoTotal(1), velocidadeMaxima(1), aceleracaoMaxima(1));
fprintf(identificacao, 'theta2_rad,%.10g,%.10g,%.10g\n', deslocamentoTotal(2), velocidadeMaxima(2), aceleracaoMaxima(2));
fprintf(identificacao, 'd3_m,%.10g,%.10g,%.10g\n', deslocamentoTotal(3), velocidadeMaxima(3), aceleracaoMaxima(3));
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_parametros_newton_euler.csv'), 'w');
fprintf(identificacao, 'Parametro,Valor,Unidade\n');
fprintf(identificacao, 'm1,%.10g,kg\nm2,%.10g,kg\nm3,%.10g,kg\ng,%.10g,m/s^2\n', ...
    par.m(1), par.m(2), par.m(3), par.g);
fprintf(identificacao, 'K1,%.10g,m\nK2,%.10g,m\nK3,%.10g,m\n', par.K1, par.K2, par.K3);
fprintf(identificacao, 'L1,%.10g,m\nL2,%.10g,m\nL3,%.10g,m\n', par.L1, par.L2, par.L3);
fprintf(identificacao, 'Q1,%.10g,m\nQ2,%.10g,m\nQ3,%.10g,m\n', par.Q1, par.Q2, par.Q3);
fprintf(identificacao, 'rc1x,%.10g,m\nrc2x,%.10g,m\nrc3x,%.10g,m\n', ...
    par.rc1(1), par.rc2(1), par.rc3(1));
fprintf(identificacao, 'b1,%.10g,N.s/m\nb2,%.10g,N.m.s/rad\nb3,%.10g,N.s/m\n', ...
    par.B(1,1), par.B(2,2), par.B(3,3));
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_esforcos_newton_euler.csv'), 'w');
fprintf(identificacao, 'Junta,MaxAbs,MeanAbs,RMS\n');
fprintf(identificacao, 'F_d1_N,%.10g,%.10g,%.10g\n', maximoAbsoluto(1), medioAbsoluto(1), valorRMS(1));
fprintf(identificacao, 'tau_theta2_Nm,%.10g,%.10g,%.10g\n', maximoAbsoluto(2), medioAbsoluto(2), valorRMS(2));
fprintf(identificacao, 'F_d3_N,%.10g,%.10g,%.10g\n', maximoAbsoluto(3), medioAbsoluto(3), valorRMS(3));
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_erro_validacao_dinamica_direta.csv'), 'w');
fprintf(identificacao, 'Coordenada,ErroMaxAbs\n');
fprintf(identificacao, 'd1_m,%.10g\ntheta2_rad,%.10g\nd3_m,%.10g\npasso_h_s,%.10g\n', ...
    erroValidacao(1), erroValidacao(2), erroValidacao(3), passo);
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_convergencia_euler.csv'), 'w');
fprintf(identificacao, 'h_s,erro_d1_m,erro_theta2_rad,erro_d3_m\n');
for k = 1:numel(passos)
    fprintf(identificacao, '%.10g,%.10g,%.10g,%.10g\n', passos(k), erroPorPasso(k,:));
end
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_efeito_duracao.csv'), 'w');
fprintf(identificacao, 'T_s,max_F_d1_N,max_tau_theta2_Nm,max_F_d3_N\n');
for k = 1:numel(duracoes)
    fprintf(identificacao, '%.10g,%.10g,%.10g,%.10g\n', duracoes(k), esforcoMaximoPorDuracao(k,:));
end
fclose(identificacao);

identificacao = fopen(fullfile(pastaTabelas, 'tabela_potencia_energia.csv'), 'w');
fprintf(identificacao, 'Junta,PotenciaMaxAbs_W,Energia_J\n');
fprintf(identificacao, 'd1,%.10g,%.10g\ntheta2,%.10g,%.10g\nd3,%.10g,%.10g\n', ...
    potenciaMaxima(1), energiaJunta(1), potenciaMaxima(2), energiaJunta(2), ...
    potenciaMaxima(3), energiaJunta(3));
fprintf(identificacao, 'total,,%.10g\n', sum(energiaJunta));
fclose(identificacao);

diagonalM11 = squeeze(matrizMassa(1,1,:));
diagonalM22 = squeeze(matrizMassa(2,2,:));
diagonalM33 = squeeze(matrizMassa(3,3,:));
identificacao = fopen(fullfile(pastaTabelas, 'resumo_numerico.csv'), 'w');
fprintf(identificacao, 'item,valor\n');
fprintf(identificacao, 'erro_decomposicao_max,%.10g\n', max(erroDecomposicao));
fprintf(identificacao, 'dif_max_NE_vs_forma_fechada,%.10g\n', erroFormaFechada);
fprintf(identificacao, 'erro_dinamica_direta_d1,%.10g\n', erroValidacao(1));
fprintf(identificacao, 'erro_dinamica_direta_theta2,%.10g\n', erroValidacao(2));
fprintf(identificacao, 'erro_dinamica_direta_d3,%.10g\n', erroValidacao(3));
fprintf(identificacao, 'M11_min,%.10g\nM11_max,%.10g\n', min(diagonalM11), max(diagonalM11));
fprintf(identificacao, 'M22_min,%.10g\nM22_max,%.10g\n', min(diagonalM22), max(diagonalM22));
fprintf(identificacao, 'M22_inicio,%.10g\nM22_fim,%.10g\n', diagonalM22(1), diagonalM22(end));
fprintf(identificacao, 'M33_min,%.10g\nM33_max,%.10g\n', min(diagonalM33), max(diagonalM33));
fclose(identificacao);

disp(['Figuras do artigo salvas em: ', pastaFiguras]);
disp(['Tabelas do artigo salvas em: ', pastaTabelas]);

%% ========================================================================
% Funcoes locais
% ========================================================================

function par = parametrosPRP()
    % Parametros aproximados adotados no artigo (Tabela 3).

    par.g = 9.81;               % [m/s^2]
    par.m = [2.0; 1.0; 2.5];    % massas dos elos [kg]

    % Dimensoes dos elos [m] nos eixos locais: K -> x, L -> y, Q -> z.
    % O elo 1 e a coluna vertical: maior dimensao em z (Q1).
    par.K1 = 0.070; par.L1 = 0.041; par.Q1 = 0.254;
    par.K2 = 0.060; par.L2 = 0.041; par.Q2 = 0.070;
    par.K3 = 0.301; par.L3 = 0.041; par.Q3 = 0.070;

    % Centros de massa nos referenciais locais [m].
    % O elo 3 termina no efetuador: o corpo se estende da ponta em
    % direcao ao eixo, logo o centro de massa fica no raio d3 - K3/2.
    par.rc1 = [0; 0; 0];
    par.rc2 = [par.K2/2; 0; 0];
    par.rc3 = [-par.K3/2; 0; 0];

    % Tensores de inercia locais (paralelepipedos) [kg.m^2].
    par.I1 = inerciaParalelepipedo(par.m(1), par.K1, par.L1, par.Q1);
    par.I2 = inerciaParalelepipedo(par.m(2), par.K2, par.L2, par.Q2);
    par.I3 = inerciaParalelepipedo(par.m(3), par.K3, par.L3, par.Q3);

    % Atrito viscoso equivalente nas juntas.
    par.B = diag([1.0, 0.05, 0.8]);
end

function inercia = inerciaParalelepipedo(massa, ladoX, ladoY, ladoZ)
    inercia = diag([ ...
        massa*(ladoY^2 + ladoZ^2)/12, ...
        massa*(ladoX^2 + ladoZ^2)/12, ...
        massa*(ladoX^2 + ladoY^2)/12]);
end

function [transformacao, posicao] = cinematicaDireta(d1, theta2, d3)
    % T03 = Trans_z(d1) * Rot_z(theta2) * Trans_x(d3)
    rotacao = rotacaoZ(theta2);
    posicao = [d3*cos(theta2); d3*sin(theta2); d1];
    transformacao = [rotacao, posicao; 0, 0, 0, 1];
end

function [d1, theta2, d3] = cinematicaInversa(px, py, pz)
    d1 = pz;
    d3 = hypot(px, py);

    if d3 < 1e-12
        % Singularidade: sobre o eixo de rotacao, theta2 e indefinido.
        theta2 = 0;
        warning('Configuracao singular: theta2 definido como 0 rad.');
    else
        theta2 = atan2(py, px);
    end
end

function [q, dq, ddq] = trajetoriaCubica(qInicial, qFinal, duracao, tempo)
    % Polinomio cubico com velocidade nula no inicio e no fim.
    delta = qFinal - qInicial;
    q   = qInicial + 3*delta*(tempo.^2)/(duracao^2) - 2*delta*(tempo.^3)/(duracao^3);
    dq  = 6*delta*tempo/(duracao^2) - 6*delta*(tempo.^2)/(duracao^3);
    ddq = 6*delta/(duracao^2) - 12*delta*tempo/(duracao^3);
end

function tau = newtonEuler(q, dq, ddq, par)
    % Algoritmo recursivo de Newton-Euler para o manipulador PRP.
    % A notacao segue as equacoes do artigo.

    z0 = [0; 0; 1];
    x0 = [1; 0; 0];

    d1 = q(1);
    theta2 = q(2);
    d3 = q(3);

    dTheta2 = dq(2);
    dD3 = dq(3);

    ddD1 = ddq(1);
    ddTheta2 = ddq(2);
    ddD3 = ddq(3);

    R2 = rotacaoZ(theta2);

    % Eixos das juntas no referencial da base.
    s1 = z0;        % junta prismatica vertical
    s2 = z0;        % junta rotativa
    s3 = R2*x0;     % junta prismatica radial

    % Origens dos referenciais.
    o1 = d1*s1;
    o2 = o1;
    o3 = o2 + d3*s3;

    gravidade = [0; 0; -par.g];

    % Varredura para frente: velocidades e aceleracoes.
    w1 = [0; 0; 0];
    wd1 = [0; 0; 0];
    ao1 = ddD1*s1;
    rc1 = par.rc1;
    ac1 = ao1 + cross(wd1, rc1) + cross(w1, cross(w1, rc1));

    ao2 = ao1;
    w2 = w1 + dTheta2*s2;
    wd2 = wd1 + ddTheta2*s2 + cross(w1, dTheta2*s2);
    rc2 = R2*par.rc2;
    ac2 = ao2 + cross(wd2, rc2) + cross(w2, cross(w2, rc2));

    r23 = d3*s3;
    ao3 = ao2 + cross(wd2, r23) + cross(w2, cross(w2, r23)) ...
        + ddD3*s3 + 2*dD3*cross(w2, s3);
    w3 = w2;
    wd3 = wd2;
    rc3 = R2*par.rc3;
    ac3 = ao3 + cross(wd3, rc3) + cross(w3, cross(w3, rc3));

    % Forcas e momentos nos centros de massa.
    I1Base = par.I1;
    I2Base = R2*par.I2*R2';
    I3Base = R2*par.I3*R2';

    F1 = par.m(1)*(ac1 - gravidade);
    F2 = par.m(2)*(ac2 - gravidade);
    F3 = par.m(3)*(ac3 - gravidade);

    N1 = I1Base*wd1 + cross(w1, I1Base*w1);
    N2 = I2Base*wd2 + cross(w2, I2Base*w2);
    N3 = I3Base*wd3 + cross(w3, I3Base*w3);

    % Varredura para tras: propagacao de forcas e momentos.
    f3 = F3;
    n3 = N3 + cross(rc3, F3);
    tau3 = dot(s3, f3);

    f2 = F2 + f3;
    n2 = N2 + cross(rc2, F2) + n3 + cross(o3 - o2, f3);
    tau2 = dot(s2, n2);

    f1 = F1 + f2;
    tau1 = dot(s1, f1);

    tau = [tau1; tau2; tau3];
end

function M = matrizDeMassa(q, par)
    % Matriz de massa por excitacao unitaria das aceleracoes articulares.
    M = zeros(3, 3);
    esforcoGravitacional = newtonEuler(q, zeros(3,1), zeros(3,1), par);

    for j = 1:3
        ddq = zeros(3, 1);
        ddq(j) = 1;
        M(:, j) = newtonEuler(q, zeros(3,1), ddq, par) - esforcoGravitacional;
    end
end

function tau = esforcoFormaFechada(q, dq, ddq, par)
    % Equacoes dinamicas em forma fechada do artigo, avaliadas de forma
    % independente do algoritmo recursivo (contraprova da Secao 5).
    massaTotal = sum(par.m);
    inerciaConstante = par.I2(3,3) + par.m(2)*(par.K2/2)^2 + par.I3(3,3);
    raioCM = q(3) - par.K3/2;

    forcaVertical = massaTotal*(ddq(1) + par.g) + par.B(1,1)*dq(1);
    torqueRotativo = (inerciaConstante + par.m(3)*raioCM^2)*ddq(2) + ...
        2*par.m(3)*raioCM*dq(3)*dq(2) + par.B(2,2)*dq(2);
    forcaRadial = par.m(3)*ddq(3) - par.m(3)*raioCM*dq(2)^2 + par.B(3,3)*dq(3);

    tau = [forcaVertical; torqueRotativo; forcaRadial];
end

function dEstado = dinamicaDireta(tempoAtual, estado, esforcoInterpolado, par)
    % Dinamica direta: ddq = M(q) \ (tau - V - G - B*dq).
    q = estado(1:3);
    dq = estado(4:6);

    tau = esforcoInterpolado(tempoAtual);

    M = matrizDeMassa(q, par);
    G = newtonEuler(q, zeros(3,1), zeros(3,1), par);
    V = newtonEuler(q, dq, zeros(3,1), par) - G;

    ddq = M \ (tau - V - G - par.B*dq);
    dEstado = [dq; ddq];
end

function rotacao = rotacaoZ(theta)
    rotacao = [
        cos(theta), -sin(theta), 0;
        sin(theta),  cos(theta), 0;
        0,           0,          1
    ];
end

function adicionarDataTips(linhas, tempo, valores, indices)
    % Marca pontos notaveis das curvas com data tips (MATLAB R2019b+).
    try
        for i = 1:numel(linhas)
            for k = indices
                datatip(linhas(i), tempo(k), valores(i, k));
            end
        end
    catch
        % Versoes antigas do MATLAB nao possuem datatip programatico.
    end
end

function salvarFigura(pasta, nomeBase)
    % Exporta a figura atual em PNG e PDF a 300 dpi.
    arquivoPng = fullfile(pasta, [nomeBase, '.png']);
    arquivoPdf = fullfile(pasta, [nomeBase, '.pdf']);

    set(gcf, 'Color', [1 1 1]);

    % Oculta a barra de ferramentas dos eixos antes de exportar.
    eixos = findall(gcf, 'Type', 'axes');
    for k = 1:numel(eixos)
        try
            eixos(k).Toolbar.Visible = 'off';
        catch
            try
                axtoolbar(eixos(k), {});
            catch
                % Versoes antigas do MATLAB nao possuem essa barra.
            end
        end
    end

    drawnow;

    try
        exportgraphics(gcf, arquivoPng, 'Resolution', 300, 'ContentType', 'image');
        exportgraphics(gcf, arquivoPdf, 'Resolution', 300, 'ContentType', 'image');
    catch
        print(gcf, arquivoPng, '-dpng', '-r300');
        print(gcf, arquivoPdf, '-dpdf', '-r300');
    end
end

function texto = fmtVirgula(valor, casas)
    % Numero com virgula decimal, como nas figuras do artigo.
    texto = strrep(sprintf('%.*f', casas, valor), '.', ',');
end

function caixaDado(eixo, x, y, texto, alinhamento, fracaoX, fracaoY)
    % Marcador de dados com caixa amarela, no estilo das figuras do artigo.
    % O deslocamento do rotulo e dado em fracao da faixa de cada eixo.
    faixaX = diff(xlim(eixo));
    faixaY = diff(ylim(eixo));
    plot(eixo, x, y, 's', 'MarkerSize', 4, 'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
    text(eixo, x + fracaoX*faixaX, y + fracaoY*faixaY, texto, ...
        'FontSize', 7, 'HorizontalAlignment', alinhamento, ...
        'BackgroundColor', [1 0.984 0.839], 'EdgeColor', [0.35 0.35 0.35], ...
        'LineWidth', 0.6, 'Margin', 2);
end

function salvarFiguraArtigo(pasta, nomeBase)
    % Exporta a figura atual para o pacote do artigo, em PDF vetorial
    % (com reserva em modo imagem) e em PNG a 300 dpi.
    arquivoPng = fullfile(pasta, [nomeBase, '.png']);
    arquivoPdf = fullfile(pasta, [nomeBase, '.pdf']);

    set(gcf, 'Color', [1 1 1]);
    drawnow;

    try
        exportgraphics(gcf, arquivoPng, 'Resolution', 300, 'ContentType', 'image');
    catch
        print(gcf, arquivoPng, '-dpng', '-r300');
    end
    try
        exportgraphics(gcf, arquivoPdf, 'ContentType', 'vector');
    catch
        try
            exportgraphics(gcf, arquivoPdf, 'Resolution', 300, 'ContentType', 'image');
        catch
            print(gcf, arquivoPdf, '-dpdf', '-r300');
        end
    end
end
