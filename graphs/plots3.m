% clc;
% close all;
% clearvars;

% Данные находятся в каталоге Data в корне проекта.
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);
dataDir = fullfile(projectDir, 'Data');

%% Эксперимент 3. Исследование влияния нормировки

historyFile = 'experiment_3_normalization_history.csv';
history = readtable(fullfile(dataDir,historyFile));

history = history(history.experiment == 3, :);

normalizationValues = [1, 0];
normalizationLabels = {'С нормировкой', 'Без нормировки'};

% Цвета вариантов метода
colors = [
    0.0000, 0.4470, 0.7410;  % Синий
    0.8500, 0.3250, 0.0980   % Оранжевый
];

% Маркеры вариантов метода
markers = {'o', 's'};

lineWidth = 1.6;
markerSize = 5;


%% Создание общей фигуры

figure('Name', 'Experiment 3: Normalization', ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'Position', [100, 100, 900, 750]);


%% Subplot 1. Норма вектора и абсолютная невязка

ax1 = subplot(2, 1, 1);


% Левая ось: норма итерационного вектора
yyaxis(ax1, 'left');

hNorm = gobjects(1, 2);

for j = 1:length(normalizationValues)

    normFlag = normalizationValues(j);

    D = history(history.normalization == normFlag, :);
    D = sortrows(D, 'iteration');

    y = D.vector_norm_after;
    y(y <= 0 | isnan(y) | isinf(y)) = NaN;

    hNorm(j) = semilogy(ax1, D.iteration, y, ...
        'LineStyle', '-', ...
        'Marker', markers{j}, ...
        'Color', colors(j, :), ...
        'MarkerFaceColor', colors(j, :), ...
        'LineWidth', lineWidth, ...
        'MarkerSize', markerSize);
    hold(ax1, 'on');

end

ylabel(ax1, '||x_k||_2');
% ylim([-inf, 1])



% Правая ось: абсолютная невязка
yyaxis(ax1, 'right');

hResidual = gobjects(1, 2);

for j = 1:length(normalizationValues)

    normFlag = normalizationValues(j);

    D = history(history.normalization == normFlag, :);
    D = sortrows(D, 'iteration');

    y = D.residual_abs;
    y(y <= 0 | isnan(y) | isinf(y)) = NaN;

    hResidual(j) = semilogy(ax1, D.iteration, y, ...
        'LineStyle', '--', ...
        'Marker', markers{j}, ...
        'Color', colors(j, :), ...
        'MarkerFaceColor', colors(j, :), ...
        'LineWidth', lineWidth, ...
        'MarkerSize', markerSize);
    hold(ax1, 'on');

end

ylabel(ax1, '||Ax_k - \lambda_k x_k||_2');
% ylim([-inf, 1])

xlabel(ax1, 'Номер итерации k');
title(ax1, 'Норма итерационного вектора и абсолютная невязка');

grid(ax1, 'on');
ax1.XMinorGrid = 'on';
ax1.YMinorGrid = 'on';
box(ax1, 'on');

% Оформление обеих вертикальных осей
ax1.YAxis(1).Color = [0.2, 0.2, 0.2];
ax1.YAxis(2).Color = [0.2, 0.2, 0.2];

legend(ax1, ...
    [hNorm, hResidual], ...
    {'Норма, с нормировкой', ...
     'Норма, без нормировки', ...
     'Невязка, с нормировкой', ...
     'Невязка, без нормировки'}, ...
    'Location', 'best');


%% Subplot 2. Апостериорная оценка и ошибка собственного значения

ax2 = subplot(2, 1, 2);


hBound = gobjects(1, 2);
hError = gobjects(1, 2);

for j = 1:length(normalizationValues)

    normFlag = normalizationValues(j);

    D = history(history.normalization == normFlag, :);
    D = sortrows(D, 'iteration');

    % Апостериорная оценка невязки
    yBound = D.residual_bound;
    yBound(yBound <= 0 | isnan(yBound) | isinf(yBound)) = NaN;

    hBound(j) = semilogy(ax2, D.iteration, yBound, ...
        'LineStyle', '-', ...
        'Marker', markers{j}, ...
        'Color', colors(j, :), ...
        'MarkerFaceColor', colors(j, :), ...
        'LineWidth', lineWidth, ...
        'MarkerSize', markerSize);

    % Абсолютная ошибка собственного значения
    yError = D.lambda_error;
    yError(yError <= 0 | isnan(yError) | isinf(yError)) = NaN;

    hError(j) = semilogy(ax2, D.iteration, yError, ...
        'LineStyle', '--', ...
        'Marker', markers{j}, ...
        'Color', colors(j, :), ...
        'MarkerFaceColor', colors(j, :), ...
        'LineWidth', lineWidth, ...
        'MarkerSize', markerSize);
    hold(ax2, 'on');

end

xlabel(ax2, 'Номер итерации k');
ylabel(ax2, 'Значение');

title(ax2, 'Апостериорная оценка и ошибка собственного значения');

grid(ax2, 'on');
ax2.XMinorGrid = 'on';
ax2.YMinorGrid = 'on';
box(ax2, 'on');

legend(ax2, ...
    [hBound, hError], ...
    {'Оценка, с нормировкой', ...
     'Оценка, без нормировки', ...
     'Ошибка, с нормировкой', ...
     'Ошибка, без нормировки'}, ...
    'Location', 'best');


%% Общий заголовок

sgtitle('Эксперимент 3. Исследование влияния нормировки');