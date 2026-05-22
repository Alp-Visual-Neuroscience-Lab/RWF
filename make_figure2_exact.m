% function simulate_RWF_Figure2
%     % Simulation parameters
%     fs = 100;        % sampling rate (Hz)
%     T = 4;           % duration (s)
%     t = 0:1/fs:T-1/fs;
%     f_mod = 1;       % modulation frequency (Hz)
% 
%     % Define stimulus trajectories
%     theta = 2*pi*f_mod*t; % for orbital
%     x_orb = cos(theta);   % circular motion
%     y_orb = sin(theta);
% 
%     x_lin = sin(theta);   % linear back-and-forth
%     y_lin = zeros(size(t));
% 
%     blink = square(2*pi*f_mod*t); % alternate between two positions
%     x_blink = blink;
%     y_blink = zeros(size(t));
% 
%     % Define three Retinotopic Weight Functions (RWFs)
%     RWF{1} = @(x,y) max(0, 1 - sqrt(x.^2+y.^2));  % radial decay (eccentricity)
%     RWF{2} = @(x,y) (x+1)/2;                      % left-to-right gradient
%     rng(1);                                       % reproducible
%     noiseMap = rand(50);                          % random map
%     RWF{3} = @(x,y) interp2(linspace(-1,1,50),linspace(-1,1,50),noiseMap,x,y,'linear',0);
% 
%     % Position modulations
%     mods = {'Orbital','Linear','Blinking'};
%     X = {x_orb, x_lin, x_blink};
%     Y = {y_orb, y_lin, y_blink};
% 
%     figure;
%     for i = 1:3 % RWF types
%         for j = 1:3 % position modulation types
%             % Compute signal
%             w = RWF{i}(X{j}, Y{j});
%             sig = w .* 1; % constant unit response
%             % FFT
%             N = length(sig);
%             f = (0:N-1)*(fs/N);
%             fftSig = abs(fft(sig))/N;
% 
%             % Plot time-domain
%             subplot(6,3,(i-1)*6 + j);
%             plot(t,sig,'k');
%             title(sprintf('RWF %d - %s',i,mods{j}));
%             xlabel('Time (s)'); ylabel('Signal');
% 
%             % Plot frequency-domain
%             subplot(6,3,(i-1)*6 + j + 3);
%             stem(f(1:N/2), fftSig(1:N/2),'k');
%             xlim([0 10]);
%             xlabel('Freq (Hz)'); ylabel('Amplitude');
%         end
%     end
%     sgtitle('Simulation of Figure 2: Retinotopic Weight Function Effects');
% end
function make_figure2_exact()
% make_figure2_exact
% Reproduces the exact panel layout of Figure 2:
% Row a: RWF radial (eccentricity decay)
% Row b: RWF left->right gradient
% Row c: RWF random map
% Col 1: RWF image
% Cols 2-4: Time-domain signals for Orbital / Blinking / Linear
% Cols 5-7: Frequency-domain magnitude for Orbital / Blinking / Linear
%
% Figure design follows the paper's Figure 2 description.

%% Parameters
fs   = 100;           % sampling rate (Hz)
T    = 4;             % seconds
t    = 0:1/fs:T-1/fs;
fmod = 1;             % position modulation frequency (Hz)
theta = 2*pi*fmod*t;

% Trajectories
r_orb = 0.7;                        % orbital radius
x_orb = r_orb*cos(theta);
y_orb = r_orb*sin(theta);

% Linear "see-saw" along x-axis (back-and-forth)
x_lin = sin(theta);                 % traverses [-1, 1] with reversals
y_lin = zeros(size(t));

% Blinking: alternate between two fixed positions each half-cycle
% Choose symmetric positions on x-axis; for (a) (radial RWF), same radius -> flat
xA = -0.7; yA = 0;
xB =  0.7; yB = 0;
blink_wave = square(2*pi*fmod*t);
x_blink = (blink_wave>0).*xA + (blink_wave<=0).*xB;
y_blink = (blink_wave>0).*yA + (blink_wave<=0).*yB;

% Pack trajectories
traj = struct( ...
    'name', {'Orbital','Blinking','Linear'}, ...
    'x',    {x_orb, x_blink, x_lin}, ...
    'y',    {y_orb, y_blink, y_lin} );

%% Build Retinotopic Weight Functions (RWFs) over [-1,1]^2
Nmap = 200;
gx = linspace(-1,1,Nmap);
gy = linspace(-1,1,Nmap);
[Xg,Yg] = meshgrid(gx,gy);

% (a) Radial linear decay with eccentricity (≈ cortical magnification proxy)
RWF{1}.name = 'a) Radial decay';
RWF{1}.map  = max(0, 1 - sqrt(Xg.^2 + Yg.^2)); % linear drop with eccentricity

% (b) Left->Right linear gradient (polar-angle anisotropy proxy)
RWF{2}.name = 'b) Left→Right gradient';
RWF{2}.map  = (Xg + 1) / 2; % 0 (left) to 1 (right)

% (c) Random spatially varying function
rng(1);
randMap = rand(Nmap);
RWF{3}.name = 'c) Random map';
RWF{3}.map  = randMap;

% Interpolants for fast sampling along trajectories
F = cell(3,1);
for i = 1:3
    F{i} = griddedInterpolant({gy,gx}, RWF{i}.map, 'linear', 'nearest');
end

%% Helper: compute signal and spectrum
getSig = @(Fi, x, y) Fi(y, x);  % note: Fi expects (Y,X) with grids gy,gx
getFFT = @(sig) deal( (0:length(sig)-1)*(fs/length(sig)), abs(fft(sig))/length(sig) );

%% Create figure with exact panel layout (3 rows × 7 cols)
f = figure('Color','w','Units','pixels','Position',[100 100 1400 900]);
tl = tiledlayout(3,7,'TileSpacing','compact','Padding','compact');

% Column headers
colHead = {'Retinotopic Weight Function', ...
           'Signal — Orbital','Signal — Blinking','Signal — Linear', ...
           'Frequency — Orbital','Frequency — Blinking','Frequency — Linear'};
for c = 1:7
    axH = nexttile(tl, c); %#ok<NASGU> % temporary anchor for header
    if c==1
        title(sprintf('\\bf%s', colHead{c}));
    else
        title(sprintf('\\bf%s', colHead{c}));
    end
end

% Reset tile index to row 1 (after headers we continue normally)
delete(findall(f,'Type','axes','-not','Tag','')); % remove temp header axes
tl = tiledlayout(3,7,'TileSpacing','compact','Padding','compact');

% Plot rows
for r = 1:3
    % --- Column 1: RWF image
    ax = nexttile(tl,(r-1)*7 + 1);
    imagesc(gx,gy,RWF{r}.map); axis image xy;
    xlabel('x'); ylabel('y');
    title(RWF{r}.name);
    set(gca,'XTick',[-1 0 1],'YTick',[-1 0 1]);
    colorbar('eastoutside'); box on;

    % Generate signals for each trajectory under this RWF
    for j = 1:3
        sig = getSig(F{r}, traj(j).x, traj(j).y);  % time-domain
        [ff, mag] = getFFT(sig);

        % --- Time-domain (cols 2–4)
        ax = nexttile(tl,(r-1)*7 + (1+j));
        plot(t, sig, 'k','LineWidth',1.2); grid on;
        xlim([0, t(end)]);
        ylim([min(sig)-0.05, max(sig)+0.05]);
        xlabel('Time (s)'); ylabel('Signal');
        if r==1
            title(sprintf('%s', traj(j).name));
        end

        % --- Frequency-domain (cols 5–7)
        ax = nexttile(tl,(r-1)*7 + (4+j));
        stem(ff(1:floor(length(ff)/2)), mag(1:floor(length(ff)/2)), ...
             'Marker','none','Color','k','LineWidth',1.0); hold on;
        % Mark fundamental & first few harmonics
        harms = (1:6)*fmod;
        for h = harms
            xline(h,'--','HandleVisibility','off');
        end
        xlim([0 10]); grid on; box on;
        xlabel('Frequency (Hz)'); ylabel('Amplitude');
        if r==1
            title(sprintf('%s', traj(j).name));
        end
    end
end

% Big super-title
sgtitle('Simulated signals and frequency-domain representations (Figure 2 layout)','FontWeight','bold');

% Row labels
annotation(f,'textbox',[0.01 0.86 0.03 0.05],'String','a)','EdgeColor','none','FontWeight','bold','FontSize',12);
annotation(f,'textbox',[0.01 0.53 0.03 0.05],'String','b)','EdgeColor','none','FontWeight','bold','FontSize',12);
annotation(f,'textbox',[0.01 0.20 0.03 0.05],'String','c)','EdgeColor','none','FontWeight','bold','FontSize',12);

end
