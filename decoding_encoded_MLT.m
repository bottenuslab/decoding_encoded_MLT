%% REFoCUS beamforming of the in-vivo data 

% ----------------------------------------------------------------------------------------------------------------------------------- % 
%   Code to generate Fig 8(a) in the paper "Phase Linear Encoding in Multi-Line Transmit Imaging: Towards Crosstalk Artifact Removal" %
% ----------------------------------------------------------------------------------------------------------------------------------- % 


% The cardiac data have been acquired with 4 different scenarios:
% 1. Single-line transmission (SLT)
% 2. Multi-line transmission (MLT): unencoded
% 3. Multi-line transmission (MLT): polarity-encoded
% 4. Multi-line transmission (MLT): delay-encoded

clear;

%% Load the acquisition parameters for cardiac data

filename = 'Cardiac_data_acq_params';
load(filename);

%% Define initial parameters

% Beamforming parameters
bf_params=[];
bf_params.x=linspace(-50e-3,50e-3,800);
endDepth=15e-2; % Maximum depth for beamfoming
bf_params.z=linspace(5e-3,endDepth,2500);

% Regularization parameter for Tikhonov regularization used in REFoCUS decoding (see decode_multiline.m)
reg_param=1; 

%% Envelope data allocation (SLT, unencoded MLT, polarity-encoded MLT, delay-encoded MLT)
env=zeros(length(bf_params.z),length(bf_params.x),4,'single'); 

%% SLT
% Load data and delays for SLT
filename = 'Cardiac_data_slt';
load(filename);

% Convert to multistatic parameters: REFoCUS decoding
nfft=2^(nextpow2(size(rf_slt,1)));
frequency=(0:nfft-1)/nfft;
f=permute(frequency(:),[3,2,1]);

% Create the H matrix for REFoCUS beamforming (Eq. 11 in the paper): SLT case
H=exp(-1j*2*pi*f.*tx_delays_slt);

rf_fsa=refocus_decode(rf_slt,H,reg_param);
r=(acq_params.t0+(0:size(rf_fsa,1)-1))/acq_params.fs*acq_params.c;
rf_focused=beamform(rf_fsa,r,acq_params.rx_pos,bf_params.x,bf_params.z);
env(:,:,1)=abs(hilbert(rf_focused));

%% MLT: Unencoded 
% Load data and delays for MLT
filename = 'Cardiac_data_mlt';
load(filename);

% Convert to multistatic parameters: REFoCUS decoding
nfft=2^(nextpow2(size(rf_mlt,1)));
frequency=(0:nfft-1)/nfft;
f=permute(frequency(:),[3,2,1]);
% Create the H matrix for REFoCUS beamforming (Eq. 12 in the paper): unencoded-MLT case
H=zeros([acq_params.n_beams/acq_params.n_mlt,size(rf_mlt,2),length(frequency)],'single');
for j=1:acq_params.n_mlt
    H=H+exp(-1j*2*pi*f.*(tx_delays_mlt(:,:,j)));
end

rf_fsa=refocus_decode(rf_mlt,H,reg_param);
r=(acq_params.t0+(0:size(rf_fsa,1)-1))/acq_params.fs*acq_params.c;
rf_focused=beamform(rf_fsa,r,acq_params.rx_pos,bf_params.x,bf_params.z);
env(:,:,2)=abs(hilbert(rf_focused));

%% MLT: Polarity Encoding
% Load data, delays and the polarity encoding matrix for polarity-encoded MLT
filename = 'Cardiac_data_mlt_polarity_enc';
load(filename);

% Convert to multistatic parameters: REFoCUS decoding
nfft=2^(nextpow2(size(rf_mlt_polarity_enc,1)));
frequency=(0:nfft-1)/nfft;
f=permute(frequency(:),[3,2,1]);
% Create the H matrix for REFoCUS beamforming (Eq. 13 in the paper): encoded-MLT case
H=zeros([acq_params.n_beams/acq_params.n_mlt,size(rf_mlt_polarity_enc,2),length(frequency),acq_params.n_mlt],'single');
for j=1:acq_params.n_mlt
    H(:,:,:,j)=W_decode(:,:,j).*exp(-1j*2*pi*f.*(tx_delays_mlt_polarity_enc(:,:,j)));
end
H_cur=sum(H,4);

rf_fsa=refocus_decode(rf_mlt_polarity_enc,H_cur,reg_param);
r=(acq_params.t0+(0:size(rf_fsa,1)-1))/acq_params.fs*acq_params.c;
rf_focused=beamform(rf_fsa,r,acq_params.rx_pos,bf_params.x,bf_params.z);
env(:,:,3)=abs(hilbert(rf_focused));

%% MLT: Delay Encoding
% Load data, delays and the delay encoding matrix for delay-encoded MLT
filename = 'Cardiac_data_mlt_delay_enc';
load(filename);

% Convert to multistatic parameters: REFoCUS decoding
nfft=2^(nextpow2(size(rf_mlt_delay_enc,1)));
frequency=(0:nfft-1)/nfft;
f=permute(frequency(:),[3,2,1]);
% Create the H matrix for REFoCUS beamforming (Eq. 13 in the paper): encoded-MLT case
H=zeros([acq_params.n_beams/acq_params.n_mlt,size(rf_mlt_delay_enc,2),length(frequency),acq_params.n_mlt],'single');
for j=1:acq_params.n_mlt
    H(:,:,:,j)=exp(-1j*2*pi*f.*((tx_delays_mlt_init(:,:,j)+encoding_delays(:,:,j))));
end
H_cur=sum(H,4);

rf_fsa=refocus_decode(rf_mlt_delay_enc,H_cur,reg_param);
r=(acq_params.t0+(0:size(rf_fsa,1)-1))/acq_params.fs*acq_params.c;
rf_focused=beamform(rf_fsa,r,acq_params.rx_pos,bf_params.x,bf_params.z);
env(:,:,4)=abs(hilbert(rf_focused));

%% Compare Figures 

[x1,z1]=meshgrid(bf_params.x,bf_params.z);
theta=atand(z1./abs(x1));
mask=theta>50;

env_slt = env(:,:,1);
env_slt=env_slt/max(env_slt(:));

env_mlt = env(:,:,2);
env_mlt=env_mlt/max(env_mlt(:));

env_mlt_polarity_enc = env(:,:,3);
env_mlt_polarity_enc=env_mlt_polarity_enc/max(env_mlt_polarity_enc(:));

env_mlt_delay_enc = env(:,:,4);
env_mlt_delay_enc=env_mlt_delay_enc/max(env_mlt_delay_enc(:));

dynamic_range = [-72 0];

hh1 = figure('Position',[426,568,1634,664]);
subplot(1,4,1);
imagesc(-bf_params.x*1e3,bf_params.z*1e3,db(env_slt.*mask),dynamic_range);axis image;colormap gray
xlabel('Lateral (mm)');
ylabel('Axial (mm)');
ax = gca;
ax.YTick = (0.02:0.04:0.14)*1000;
tt = title({'SLT',''});
set(gcf,'Color','w');


subplot(1,4,2);
imagesc(-bf_params.x*1e3,bf_params.z*1e3,db(env_mlt.*mask),dynamic_range);axis image;colormap gray
xlabel('Lateral (mm)');
ax = gca;
ax.YTick = [];
tt = title({'Coventional','MLT'});
set(gcf,'Color','w');


subplot(1,4,3);
imagesc(-bf_params.x*1e3,bf_params.z*1e3,db(env_mlt_polarity_enc.*mask),dynamic_range);axis image;colormap gray
xlabel('Lateral (mm)');
ax = gca;
ax.YTick = [];
tt = title({'Polarity-Encoded','MLT'});
set(gcf,'Color','w');


subplot(1,4,4);
imagesc(-bf_params.x*1e3,bf_params.z*1e3,db(env_mlt_delay_enc.*mask),dynamic_range);axis image;colormap gray
xlabel('Lateral (mm)');
ax = gca;
ax.YTick = [];
tt = title({'Delay-Encoded','MLT'});
set(gcf,'Color','w');
c = colorbar;
pos_ax = get(gca,'Position'); % current axes position
set(gca,'Position',[pos_ax(1) pos_ax(2) pos_ax(3) pos_ax(4)]); 
c.Ticks = (-65:20:0);

sg = sgtitle('REFoCUS Decoding');
sg.FontWeight = "bold";


% % Load the saved figures
% imshow('decoded_MLT.png')

