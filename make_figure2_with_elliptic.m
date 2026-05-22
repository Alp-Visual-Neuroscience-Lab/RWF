function make_figure2_with_elliptic()
% make_figure2_with_elliptic
% Reproduces Figure 2 layout with an extra row (d) for an Elliptic Decay RWF.
% Rows:
%   a) Radial decay
%   b) Left->Right gradient
%   c) Random map
%   d) Elliptic decay (new)
% Col 1: RWF image
% Cols 2-4: Time-domain signals for Orbital / Blinking / Linear
% Cols 5-7: Frequency-domain magnitude for Orbital / Blinking / Linear

%% Parameters
fs   = 100;         % sampling rate (Hz)
T    = 4;           % seconds
t    = 0:1/fs:T-1/fs;
fmod = 1;           % modulation frequency (Hz)
theta = 2*pi*fmod*t;

% Trajectories
r_orb = 0.7;                      % orbital radius
x_orb = r_orb*cos(theta);
y_orb = r_orb*sin(theta);

x_lin = sin(theta);               % linear back-and-forth along x
y_lin = zeros(size(t));

% Blinking between two fixed points (half-cycle each)
xA = -0.7; yA = 0;
xB =  0.7; yB = 0;
blink_wave = square(2*pi*fmod*t);
x_blink = (blink_wave>0).*xA + (blink_wave<=0).*xB;
y_blink = (blink_wave>0).*yA + (blink_wave<=0).*yB;

traj = struct( ...
    'name', {'Orbital','Blinking','Linear'}, ...
    'x',    {x_orb, x_blink, x_lin}, ...
    'y',    {y_orb, y_blink, y_lin} );

%% Build Retinotopic Weight Functions (RWFs) over [-1,1]^2
Nmap = 200;
gx = linspace(-1,1,Nmap);
gy = linspace(-1,1,Nmap);
[Xg,Yg] = meshgrid(gx,gy);

% (a) Radial linear decay (proxy for eccentricity dependence)
RWF{1}.name = 'a) Radial decay';
RWF{1}.map  = max(0, 1 - sqrt(Xg.^2 + Yg.^2));

% (b) Left->Right linear gradient (polar-angle anisotropy proxy)
RWF{2}.name = 'b) Left→Right gradient';
RWF{2}.map  = (Xg + 1) / 2;  % 0..1 from left to right

% (c) Random spatially varying map
rng(1);
RWF{3}.name = 'c) Random map';
RWF{3}.map  = rand(Nmap);

% (d) Elliptic decay (NEW): 1 - sqrt((x')^2/a^2 + (y')^2/b^2), clipped to [0,1]
% Control aspect ratio and rotation here:
a_semiaxis = 1.0;    % x semi-axis scale (>1 makes slower decay along x')
b_semiaxis = 0.6;    % y semi-axis scale (<1 makes faster decay along y')
phi_deg    = 30;     % rotation of ellipse major axis (degrees, CCW)
phi        = deg2rad(phi_deg);

% rotate grid: [x'; y'] = R(-phi)*[x; y] so ellipse rotates +phi visually
Xp =  cos(phi)*Xg + sin(phi)*Yg;
Yp = -sin(phi)*Xg + cos(phi)*Yg;

ell_radius = sqrt( (Xp./a_semiaxis).^2 + (Yp./b_semiaxis).^2 );
ell_map    = max(0, 1 - ell_radius); % linear falloff inside ellipse
ell_map(ell_radius>1) = 0;

RWF{4}.name = sprintf('d) Elliptic decay (\\phi=%d^\\circ, a=%.2f, b=%.2f)', ...
                      phi_deg, a_semiaxis, b_semiaxis);
RWF{4}.map  = ell_map;

% Interpolants for trajectory sampling (grids are gy,gx ordering)
F = cell(numel(RWF),1);
for i = 1:numel(RWF)
    F{i} = griddedInterpolant({gy,gx}, RWF{i}.map, 'linear', 'nearest');
end

%% Helpers
getSig = @(Fi, x, y) Fi(y, x);  % Fi expects (Y,X) coords
getFFT = @(sig) deal( (0:length(sig)-1)*(fs/length(sig)), abs(fft(sig))/length(sig) );

%% Figure: 4 rows × 7 cols
f = figure('Color','w','Units','pixels','Position',[80 60 1500 1000]);
tl = tiledlayout(4,7,'TileSpacing','compact','Padding','compact');

% Column headers
hdrs = {'Retinotopic Weight Function', ...
        'Signal — Orbital','Signal — Blinking','Signal — Linear', ...
        'Frequency — Orbital','Frequency — Blinking','Frequency — Linear'};

for c = 1:7
    ax = nexttile(tl,c);
    axis off;
    title(sprintf('\\bf%s',hdrs{c}));
end

% Remove header axes and reset grid
delete(findall(f,'Type','axes'));
tl = tiledlayout(4,7,'TileSpacing','compact','Padding','compact');

% Plot each row
for r = 1:numel(RWF)
    % --- Column 1: RWF image
    ax = nexttile(tl,(r-1)*7 + 1);
    imagesc(gx,gy,RWF{r}.map); axis image xy;
    xlabel('x'); ylabel('y');
    title(RWF{r}.name);
    set(gca,'XTick',[-1 0 1],'YTick',[-1 0 1]);
    colorbar('eastoutside'); box on;

    % --- Columns 2–4: time-domain for each movement
    % --- Columns 5–7: frequency-domain for each movement
    for j = 1:3
        sig = getSig(F{r}, traj(j).x, traj(j).y);
        [ff, mag] = getFFT(sig);

        % Time domain
        ax = nexttile(tl,(r-1)*7 + (1+j));
        plot(t, sig, 'k','LineWidth',1.2); grid on; box on;
        xlim([0, t(end)]);
        yl = [min(sig)-0.05, max(sig)+0.05];
        if yl(1)==yl(2), yl = yl + [-0.05 0.05]; end
        ylim(yl);
        xlabel('Time (s)'); ylabel('Signal');
        if r==1, title(traj(j).name); end

        % Frequency domain (mark 1..6 harmonics)
        ax = nexttile(tl,(r-1)*7 + (4+j));
        half = floor(length(ff)/2);
        stem(ff(1:half), mag(1:half), 'Marker','none','Color','k','LineWidth',1.0);
        hold on;
        harms = (1:6)*fmod;
        for h = harms
            xline(h,'--','HandleVisibility','off');
        end
        xlim([0 10]); grid on; box on;
        xlabel('Frequency (Hz)'); ylabel('Amplitude');
        if r==1, title(traj(j).name); end
    end
end

% Super-title
sgtitle(sprintf(['Simulated signals and frequency-domain representations ' ...
                 '(Figure 2 layout + Elliptic Decay)']), 'FontWeight','bold');

% Row labels
annotation(f,'textbox',[0.012 0.87 0.04 0.04],'String','a)','EdgeColor','none','FontWeight','bold','FontSize',12);
annotation(f,'textbox',[0.012 0.65 0.04 0.04],'String','b)','EdgeColor','none','FontWeight','bold','FontSize',12);
annotation(f,'textbox',[0.012 0.43 0.04 0.04],'String','c)','EdgeColor','none','FontWeight','bold','FontSize',12);
annotation(f,'textbox',[0.012 0.21 0.04 0.04],'String','d)','EdgeColor','none','FontWeight','bold','FontSize',12);

end
