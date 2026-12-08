%% ---------------- main ----------------
ROI_dir = dir('D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\Matlab');
ROI_dir = ROI_dir(~ismember({ROI_dir.name}, {'.', '..'}));

% Render settings
ds      = 4;      % downsample factor (increase if rendering is slow)
smoothK = 1;      % Gaussian smoothing kernel size for nicer surfaces

noise_lvls = {'000', '025', '050', '075', '100', '125', '150', '175', '200'};

figdir = 'D:\GitHub Repos\HeLa-Cell-Segmentation\Figures\3D';
if ~exist(figdir, 'dir')
    mkdir(figdir)
end

for k=1:numel(ROI_dir)
% for k=1:1
    for j=1:length(noise_lvls)
    % for j=1:1
        level = noise_lvls{j};
        folder = ROI_dir(k);
        if ~folder.isdir
            continue
        end

        % Load segmentations (logical 3D arrays)
        ROI_id = folder.name(6:11);
        cell_dir = fullfile('D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\Matlab\', folder.name)

        nuc_filename = sprintf('%s_%s_Nuclei.mat', ROI_id, level);
        cell_filename = sprintf('%s_%s_Cell.mat', ROI_id, level);
        mito_filename = sprintf('%s_%s_Mito.mat', ROI_id, level);

        load(fullfile(cell_dir, nuc_filename), 'Hela_nuclei');
        memb        = loadMask(fullfile(cell_dir, cell_filename));
        mito        = loadMask(fullfile(cell_dir, mito_filename)) & memb;

        fig = figure('Color','w','Position',[100 100 560 520]); hold on

        addSurface(memb, ds, smoothK, [0.6 0.6 0.6], 0.08);   % gray
        addSurface(Hela_nuclei,  ds, smoothK, [0.35 0.35 1], 0.3);   % blue
        addSurface(mito, ds, smoothK, [0.1 0.5 0.1], 0.18);    % green

        % Axes, view, lighting
        axis off; grid off; box off
        % set(gca,'xticklabel',[])
        daspect([5 5 1])                  % true proportions (z is much shorter than x/y)
        xlim([0 2000]); ylim([0 2000]); zlim([0 300])
        set(gca, 'FontSize', 9, 'Projection', 'perspective')
        view(-25, 25)                     % azimuth, elevation: tweak to match your angle
        camlight('headlight'); camlight('right')
        lighting gouraud
        material dull
        
        % Transparent BG
        set(gca, 'Color', 'none');
        

        figfile = sprintf('Figure_%s_%s.pdf', ROI_id, level);
        exportgraphics(fig, fullfile(figdir, figfile), 'BackgroundColor', 'none')
    end
end


%% ---------- helper functions ----------
function V = loadMask(fname)
    S = load(fname);
    f = fieldnames(S);
    V = logical(S.(f{1}));        % uses the first variable in the .mat file
end

function addSurface(V, ds, k, col, alpha)
    if isempty(V) || ~any(V(:)), return, end       % empty mask: nothing to add

    V  = V(1:ds:end, 1:ds:end, 1:ds:end);          % downsample
    if ~any(V(:)), return, end                     % object lost by downsampling

    Vs = smooth3(double(V), 'gaussian', k);        % smooth binary mask
    fv = isosurface(Vs, 0.3);
    if isempty(fv.vertices), return, end           % smoothing pushed it below the threshold

    fv.vertices = (fv.vertices - 1) * ds + 1;
    fv.vertices = fv.vertices(:, [2 1 3]);
    patch(fv, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', alpha);
end