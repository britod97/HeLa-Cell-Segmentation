%% ---------- main script ----------
base_dir = 'D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\Matlab';

ROI_dir = dir(base_dir);
ROI_dir = ROI_dir([ROI_dir.isdir] & ~ismember({ROI_dir.name}, {'.', '..'}));   % folders only

% Render settings
ds      = 8;      % downsample factor
smoothK = 1;      % Gaussian smoothing kernel size

noise_lvls = {'000','025','050','075','100','125','150'};%,'175','200'};
nRows = numel(noise_lvls);
nCols = numel(ROI_dir);

fig = figure('Color','w','Position',[50 50 300*nCols 250*nRows]);
tl  = tiledlayout(fig, nRows, nCols, 'TileSpacing','none', 'Padding','compact');

for k = 1:nCols
    folder   = ROI_dir(k);
    ROI_id   = folder.name(6:11);                 % e.g. 'ROI_07'
    cell_dir = fullfile(base_dir, folder.name);

    for j = 1:nRows
        level = noise_lvls{j};

        nuc_file  = fullfile(cell_dir, sprintf('%s_%s_Nuclei.mat', ROI_id, level));
        cell_file = fullfile(cell_dir, sprintf('%s_%s_Cell.mat',   ROI_id, level));
        mito_file = fullfile(cell_dir, sprintf('%s_%s_Mito.mat',   ROI_id, level));

        % Row-major placement: row = noise level, column = ROI
        ax = nexttile(tl, (j-1)*nCols + k);
        hold(ax, 'on')

        if all(isfile({nuc_file, cell_file, mito_file}))
            nuc  = logical(load(nuc_file, 'Hela_nuclei').Hela_nuclei);
            memb = loadMask(cell_file);
            mito = loadMask(mito_file) & memb;    % keep mitochondria inside the cell

            addSurface(memb, ds, smoothK, [0.6 0.6 0.6], 0.15);
            addSurface(nuc,  ds, smoothK, [0.35 0.35 1], 0.35);
            addSurface(mito, ds, smoothK, [0.1 0.5 0.1], 0.5);

            daspect(ax, [1 1 1])
            xlim(ax, [0 2000]); ylim(ax, [0 2000]); zlim(ax, [0 300])
            set(ax, 'Projection', 'perspective')
            view(ax, -25, 65)
            camlight(ax, 'headlight'); camlight(ax, 'right')
            lighting(ax, 'gouraud'); material(ax, 'dull')
        else
            text(ax, 0.5, 0.5, 'missing', 'Units','normalized', ...
                'HorizontalAlignment','center', 'Color',[0.6 0 0]);
        end
        axis(ax, 'off')

        % Column header (top row only)
        if j == 1
            title(ax, strrep(ROI_id, '_', ' '), 'FontSize', 11);
        end
        % Row label (first column only); axis is off, so use text()
        if k == 1
            text(ax, -0.02, 0.5, ['noise ' level], 'Units','normalized', ...
                'Rotation',90, 'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', 'FontSize',11);
        end
        drawnow limitrate
    end
end

% exportgraphics(fig, 'noise_grid.png', 'Resolution', 300)

%% ---------- helper functions (must be at the END of a script file) ----------
function V = loadMask(fname)
    S = load(fname);
    f = fieldnames(S);
    V = logical(S.(f{1}));
end

function addSurface(V, ds, k, col, alpha)
    V  = V(1:ds:end, 1:ds:end, 1:ds:end);
    Vs = smooth3(double(V), 'gaussian', k);
    fv = isosurface(Vs, 0.3);
    if isempty(fv.vertices), return, end          % nothing to draw (e.g. empty mask)
    fv.vertices = (fv.vertices - 1) * ds + 1;
    fv.vertices = fv.vertices(:, [2 1 3]);
    patch(fv, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', alpha);
end