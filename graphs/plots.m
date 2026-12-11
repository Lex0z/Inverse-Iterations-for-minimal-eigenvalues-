clc;
close all;
clearvars;

% Данные находятся в каталоге Data в корне проекта.
scriptDir1 = fileparts(mfilename('fullpath'));
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);
dataDir = fullfile(projectDir, 'Data');
% dataDir = 'C:\Users\2pm4\source\repos\Lex0z\Inverse-Iterations-for-minimal-eigenvalues-\Data\';

accuracyData = readResults(fullfile(dataDir, 'experiment_1_accuracy.csv'));
separationData = readResults(fullfile(dataDir, 'experiment_2_separation.csv'));
% normalizationData = readResults(fullfile(dataDir, 'experiment_3_normalization.csv'));

%% Эксперимент 1. Влияние требуемой точности epsilon
% В CSV хранится одна итоговая строка на каждый запуск метода.
accuracyFinal = finalRows(accuracyData);
accuracyFinal = sortrows(accuracyFinal, 'epsilon');

figure('Name', 'Эксперимент 1. Влияние точности', 'Color', 'w');

subplot(1, 2, 1);
loglog(accuracyFinal.epsilon, omitZerosForLog(accuracyFinal.lambda_error), 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
hold on;
loglog(accuracyFinal.epsilon, omitZerosForLog(accuracyFinal.residual_abs), 's-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
loglog(accuracyFinal.epsilon, omitZerosForLog(accuracyFinal.residual_rel), 's-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
loglog(accuracyFinal.epsilon, accuracyFinal.epsilon, '--', ...
    'LineWidth', 1.2, 'MarkerSize', 6);
grid on;
box on;
xlabel('Требуемая точность, epsilon');
title('Влияние заданной точности');
legend('Абсолютная ошибка','Абсолютная невязка', 'Относительная невязка', 'Location','best');

subplot(1, 2, 2);
semilogx(accuracyFinal.epsilon, accuracyFinal.iteration, 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
grid on;
box on;
xlabel('Требуемая точность, epsilon');
ylabel('Число итераций');
title('Число итераций от заданной точности');

%% Эксперимент 2. Влияние коэффициента сходимости q
separationFinal = finalRows(separationData);
separationFinal = sortrows(separationFinal, 'q');
eps = max(separationFinal.epsilon);

figure('Name', 'Эксперимент 2. Влияние q', 'Color', 'w');

subplot(1, 2, 1);
loglog(separationFinal.q, omitZerosForLog(separationFinal.lambda_error), 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6); hold on;
loglog(separationFinal.q, omitZerosForLog(separationFinal.residual_abs), 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
loglog(separationFinal.q, omitZerosForLog(separationFinal.residual_rel), 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);

grid on;
box on;
xlabel('Коэффициент сходимости, q');
ylabel('Абсолютная ошибка собственного значения');
title(sprintf("Итоговая ошибка при $\\varepsilon$ = %.0e", eps), 'Interpreter', 'latex');
legend('Абсолютная ошибка','Абсолютная невязка', 'Относительная невязка', 'Location','best');

subplot(1, 2, 2);
semilogx(separationFinal.q, separationFinal.iteration, 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 6);
ylim([0 inf]) 
grid on;
box on;
xlabel('Коэффициент сходимости, q');
ylabel('Число итераций');
title('Скорость сходимости');



%% Эксперимент 3. Влияние нормировки

plots3

% figure('Name', 'Эксперимент 3. Влияние нормировки', 'Color', 'w');
% 
% subplot(1, 2, 1);
% hold on;
% for repeat = unique(normalizationData.repeat)'
%     rows = normalizationData(normalizationData.repeat == repeat, :);
%     if rows.normalization(1) == 1
%         label = 'С нормировкой';
%     else
%         label = 'Без нормировки';
%     end
%     semilogy(rows.iteration, omitZerosForLog(rows.vector_norm), 'o-', ...
%         'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', label);
% end
% hold off;
% grid on;
% box on;
% xlabel('Номер итерации');
% ylabel('Норма собственного вектора');
% title('Изменение нормы вектора');
% ylim([0,1]);
% legend('Location', 'best');
% 
% subplot(1, 2, 2);
% hold on;
% for repeat = unique(normalizationData.repeat)'
%     rows = normalizationData(normalizationData.repeat == repeat, :);
%     if rows.normalization(1) == 1
%         label = 'С нормировкой';
%     else
%         label = 'Без нормировки';
%     end
%     semilogy(rows.iteration, omitZerosForLog(rows.residual_rel), 'o-', ...
%         'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', label);
% end
% hold off;
% grid on;
% box on;
% xlabel('Номер итерации');
% ylabel('Относительная невязка');
% title('Сходимость по невязке');
% legend('Location', 'best');

%% Локальные функции
function data = readResults(filePath)
    if ~isfile(filePath)
        error('Файл результатов не найден: %s', filePath);
    end

    data = readtable(filePath, 'TextType', 'string');
    required = {'experiment', 'repeat', 'epsilon', 'q', 'normalization', ...
                'iteration', 'lambda_est', 'lambda_exact', 'lambda_error', ...
                'residual_abs', 'residual_rel', 'vector_norm', 'stop_reason'};
    missing = setdiff(required, data.Properties.VariableNames);
    if ~isempty(missing)
        error('В файле %s отсутствуют столбцы: %s', ...
            filePath, strjoin(missing, ', '));
    end
end

function final = finalRows(data)
    if any(data.stop_reason == "running")
        error('CSV содержит промежуточные строки старого формата. Перезапустите программу.');
    end
    final = data;
    if height(final) == 0
        error('В таблице нет результатов запусков.');
    end
end

function values = omitZerosForLog(values)
    % Ноль нельзя отобразить на логарифмической оси.
    % Не заменяем его на realmin: это создавало искусственную ошибку порядка 1e-308.
    % NaN заставляет MATLAB пропустить соответствующую точку на графике.
    values(~isfinite(values) | values <= 0) = NaN;
end
