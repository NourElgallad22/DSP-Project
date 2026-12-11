%% Part.II Multi-Band Speech Equalizer for Podcast Enhancement
clear; clc; close all;

% 1. audio file i/p & validation
while true
    filename = input('Enter audio file name: ','s');
    if(isfile(filename))
        [x,fs_in] = audioread(filename);
        break;
    else
        fprintf('File not found. Please check the file name and try again.\n');
    end
end

% converting to mono
if(size(x,2) > 1)
    x = mean(x,2);
end
max_samples = min(length(x),10*fs_in);
x = x(1:max_samples);

% 2. Modes of Operation
fprintf("\nSelect Mode of Operation:\n");
fprintf(' 1) Preset Mode\n');
fprintf(' 2) Custom Mode\n');
mode = input('Enter mode choice (1 or 2): ');
while(mode ~= 1 && mode ~= 2)
    mode = input('Invalid choice.\nEnter mode choice (1 or 2): ');
end
if(mode == 1)
    freqBands = [0,200,500,1000,2000,4000,6000,10000,20000];
    bandNum = 8;
else
    bandNum = input('Enter number of frequency bands (4 to 12): ');
    while(isempty(bandNum) || bandNum < 4 || bandNum > 12 || mod(bandNum,1) ~= 0)
        bandNum = input('Invalid Input!\nEnter number of frequency bands (4 to 12): ');
    end
    freqBands = zeros(1,bandNum+1);
    freqBands(1) = 0;
    freqBands(end) = 20000;
    fprintf('Enter %d cutoff frequencies in Hz: \n',bandNum-1);
    for k = 2:bandNum
        edgeVal = input(sprintf(' Cutoff %d (between %.0f and 20000 hz): ',k-1,freqBands(k-1)));
        while(isempty(edgeVal) || edgeVal <= freqBands(k-1) || edgeVal >= 20000)
            edgeVal = input(sprintf(' Must be between %.0f and 20000 hz, Re-enter: ',freqBands(k-1)));
        end
        freqBands(k) = edgeVal;
    end
end

% 1. Gain of Each freq band (in dB)
gain = zeros(1,bandNum);
fprintf('\nEnter Gain (in dB) for each band:\n');
for i = 1:bandNum
    g_in = input(sprintf(' Band %d [%.0f - %.0f Hz] Gain (dB): ',i,freqBands(i),freqBands(i+1)));
    while(isempty(g_in))
        g_in = input(sprintf('Please enter a numeric dB value: '));
    end
    gain(i) = g_in;
end
linearGain = 10.^(gain/20);

% 1. Filter Type, Window & Order
fprintf("\nSelect Filter Type:\n");
fprintf(' 1) FIR\n');
fprintf(' 2) IIR\n');
type = input('Enter type (1 or 2): ');
while(type ~= 1 && type ~= 2)
    type = input('Invalid choice.\nEnter filter choice (1 or 2): ');
end
if(type == 1)
    fprintf("\nSelect FIR Window Type:\n");
    fprintf(' 1) Hamming\n');
    fprintf(' 2) Hanning\n');
    fprintf(' 3) Blackman\n');
    window = input('Enter window type (1, 2, or 3): ');
    while(window ~= 1 && window ~= 2 && window ~= 3)
        window = input('Invalid choice.\nEnter filter window type (1, 2, or 3): ');
    end
    defaultOrder = 64;
else
    fprintf("\nSelect IIR Window Type:\n");
    fprintf(' 1) Butterworth\n');
    fprintf(' 2) Chebyshev Type I\n');
    fprintf(' 3) Chebyshev Type II\n');
    window = input('Enter window type (1, 2, or 3): ');
    while(window ~= 1 && window ~= 2 && window ~= 3)
        window = input('Invalid choice.\nEnter filter window type (1, 2, or 3): ');
    end
    defaultOrder = 4;
end
order = input(sprintf('\nEnter Filter Order (press ENTER for default order = %d): ',defaultOrder));
if(isempty(order))
    filterOrder = defaultOrder;
else
    filterOrder = order;
end

% 1. O/P Sample Rate
fprintf('\nSelect Output Sample Rate (Input fs = %d Hz):\n',fs_in);
fprintf(' 1) Original Rate (%d Hz)\n',fs_in);
fprintf(' 2) Multiplies by 4 (%d Hz)\n',fs_in*4);
fprintf(' 3) Reduced to Half (%d Hz)\n',floor(fs_in/2));
fprintf(' 4) Custom Sample Rate\n');
choice = input('Enter choice (1-4): ');
switch choice
    case 1
        fs_out = fs_in;
    case 2
        fs_out = fs_in*4;
    case 3
        fs_out = floor(fs_in/2);
    case 4
        fs_out = input('Enter custom o/p sample rate in Hz: ');
    otherwise
        fs_out = fs_in;
end

% 3. FIR Filter Designs & Analysis
Bband = cell(1,bandNum); % 2sta5demt cell badal array bcz 3ndohom size freedom 2ktar mn el array fa we can us in both FIR w IIR
Aband = cell(1,bandNum);
for b = 1:bandNum
    f_low = freqBands(b);
    f_high = freqBands(b+1);

    if(f_low >= (fs_in/2))
        fprintf('Warning: Band %d [%.0f - %.0f Hz] exceeds Nyquist limit (%.0f Hz). Muting Band.\n',b,f_low,f_high,fs_in/2);
        Bband{b} = 0; % zero gain mutes band safely
        Aband{b} = 1;
        continue; % skips filter design & plotting for this band
    end

    if(type == 1)
        bcoeff = customFIRBand(filterOrder,f_low,f_high,fs_in,window);
        acoeff = 1;
        Bband{b} = bcoeff;
        Aband{b} = acoeff;
        
        analyzeFIRBand(bcoeff,acoeff,fs_in,b); %per-band plot
    else
        [bcoeff,acoeff,z_band,p_band] = customIIRBand(filterOrder,f_low,f_high,fs_in,window);
        Bband{b} = bcoeff;
        Aband{b} = acoeff;

        analyzeIIRBand(bcoeff,acoeff,z_band,p_band,fs_in,b);
    end
end

%4. signal processing chain
x=x(:).';
N_sig=length(x);
y_eq=zeros(1,N_sig);

for b=1:bandNum
    band_out=my_filter2(Bband{b},Aband{b},x);
    y_eq=y_eq+linearGain(b)*band_out;
end
max_val=max(abs(y_eq));
if max_val>1
    y_eq=y_eq/max_val;
end

%5. o/p sample rate conv
if fs_out==fs_in
    y_out=y_eq;
elseif fs_out>fs_in
    %upsampling
    L_up=round(fs_out/fs_in);
    y_up=zeros(1,N_sig*L_up);
    y_up(1:L_up:end)=y_eq;
    [b_aa,a_aa,~,~]=customIIRBand(4,0,fs_in/2-100,fs_out,1);
    y_out=L_up*my_filter2(b_aa,a_aa,y_up);
else 
    %downsampling
    M_down=round(fs_in/fs_out);
    [b_aa,a_aa,~,~]=customIIRBand(4,0,fs_out/2-100,fs_in,1);
    y_filt=my_filter2(b_aa,a_aa,y_eq);
    y_out=y_filt(1:M_down:end);
end

%normalize o/p
if max(abs(y_out))>0
    y_out=0.95*y_out/max(abs(y_out));
end

%6. og vs processed 
t_in=(0:length(x)-1)/fs_in;
t_out=(0:length(y_out)-1)/fs_out;

figure;
subplot(2,2,1);
plot(t_in,x,'b'); grid on;
title(sprintf('Original Speech in Time Domain (fs= %d Hz)',fs_in));
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2,2,2);
plot(t_out,y_out,'r'); grid on;
title(sprintf('Equalized Speech in Time Domain (fs= %d Hz)',fs_out));
xlabel('Time (s)');
ylabel('Amplitude');

N_fft_sig=2^nextpow2(max(length(x),length(y_out)));
X_spec=abs(fft(x,N_fft_sig))/length(x);
Y_spec=abs(fft(y_out,N_fft_sig))/length(y_out);
f_in_axis=linspace(0,fs_in/2,N_fft_sig/2+1);
f_out_axis=linspace(0,fs_out/2,N_fft_sig/2+1);

subplot(2,2,3);
plot(f_in_axis,20*log10(X_spec(1:N_fft_sig/2+1)+1e-12),'b'); 
grid on;
title(sprintf('Original Speech (Magnitude Spectrum)'));
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
xlim([0 max(fs_in,fs_out)/2]);

subplot(2,2,4);
plot(f_out_axis,20*log10(Y_spec(1:N_fft_sig/2+1)+1e-12),'r'); 
grid on;
title(sprintf('Equalized Speech (Magnitude Spectrum)'));
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
xlim([0 max(fs_in,fs_out)/2]);

%welch psd cmp
win_psd=min(1024, floor(length(y_out)/4));
ov_psd=floor(win_psd/2);
[psd_og,f_psd_in]=my_welch_psd2(x,win_psd,ov_psd,2048,fs_in);
[psd_eq,f_psd_out]=my_welch_psd2(y_out,win_psd,ov_psd,2048,fs_out);

figure; %welch
plot(f_psd_in,10*log10(psd_og+1e-12),'b','LineWidth',1.1);
hold on;
plot(f_psd_out,10*log10(psd_eq+1e-12),'r','LineWidth',1.1);
grid on; 
title('Welch Power Spectral Density (PSD) Original vs. Equalized');
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
legend('Original Speech','Equalized Ouput');

%stft spectrogram
win_stft=min(512,floor(length(y_out)/8));
ov_stft=floor(0.75*win_stft);
[S_og,f_stft_in,t_stft_in]=my_stft2(x,win_stft,ov_stft,1024,fs_in);
[S_eq,f_stft_out,t_stft_out]=my_stft2(y_out,win_stft,ov_stft,1024,fs_out);

figure; %spectrograms
subplot(2,1,1);
imagesc(t_stft_in,f_stft_in,20*log10(abs(S_og)+1e-12));
axis xy; colorbar; clim([-80 0]);
title('STFT Spectrogram - Original Speech');
xlabel('Time (s)'); 
ylabel('Frequency (Hz)');

subplot(2,1,2);
imagesc(t_stft_out,f_stft_out,20*log10(abs(S_eq)+1e-12));
axis xy; colorbar; clim([-80 0]);
title('STFT Spectrogram - Equalized Output');
xlabel('Time (s)'); 
ylabel('Frequency (Hz)');

%7.playback&save
out_filename=sprintf('equalized_output_%dHz.wav',fs_out);
audiowrite(out_filename,y_out(:),fs_out);
fprintf('\nSaved equalized audio to: %s\n',out_filename);
fprintf('Playing equalized audio...\n');
sound(y_out,fs_out);


% helper functions for filters

function b = customFIRBand(order,f_low,f_high,fs,window) % 'b' is filter coefficients
    if(mod(order,2) ~= 0) % if odd it makes it even 3shan alpha teb2a int (type 1 linear phase FIR)
        order = order + 1;
    end
    M = order;
    n = 0:M;
    alpha = M/2; % centre of array n 
    m = n - alpha; % makes centre at zero range(-M/2 to M/2) for symmetric impulse response
    w1 = 2*pi*f_low/fs; % normalize freq (from Hz to rad/sample)
    if(f_high >= fs/2)
        f_high = fs/2 -1; % prevent Nyquist aliasing on lower-fs audio file
    end
    w2 = 2*pi*f_high/fs; % normalize freq
    hd = zeros(1,M+1);
    for idx = 1:M+1 % calculate ideal impulse response (hd) 
        if(m(idx) == 0)
            if(f_low == 0)
                hd(idx) = w2 / pi;
            else
                hd(idx) = (w2 - w1) / pi;
            end
        else
            if(f_low == 0)
                hd(idx) = sin(w2*m(idx)) / (pi*m(idx)); % LPF (sinc(w2*m))
            else
                hd(idx) = (sin(w2*m(idx)) - sin(w1*m(idx))) / (pi*m(idx)); % BPF (sinc(w2*m)-sinc(w1*m))
            end
        end
    end
    switch window % generating window
        case 1 % Hamming
            w = 0.54 - 0.46 *cos(2*pi*n/M); %(~53 dB)
        case 2 % Hanning
            w = 0.50 - 0.50*cos(2*pi*n/M); %(~44 dB)
        case 3 % Blackman
            w = 0.42 - 0.5*cos(2*pi*n/M) + 0.08*cos(4*pi*n/M); %(~74 dB)
        otherwise
            error('Invalid Window Type!!');
    end
    b = hd .* w; % apply window to impulse response 
    f_centre = (f_low + f_high)/2;
    w_centre = 2*pi*f_centre/fs;
    H_centre = abs(sum(b.*exp(-1j*w_centre*n)));
    if(H_centre > 1e-6)
        b = b/H_centre; %ensures 0 dB gain in middle of the band
    end
    %b = hd .* w; % apply window to impulse response 
end

function [H,f] = my_freqz2(b,a,N,fs) % DTFT freq response [0,fs/2] 
    f = linspace(0,fs/2,N);
    w = 2*pi*f/fs;
    H = zeros(1,N);
    for k = 1:N
        z_inv = exp(-1j*w(k)*(0:length(b)-1));
        numerator = sum(b.*z_inv);
        z_inv_a = exp(-1j*w(k)*(0:length(a)-1));
        denom = sum(a.*z_inv_a);
        H(k) = numerator/denom;
    end
end

function r = my_roots2(c) % uses companion matrix eigenvalues
    c = c(:).';
    idx = find(abs(c) > 1e-14);
    c = c(idx(1):idx(end));
    n = length(c) - 1;
    if(n < 1)
        r = [];
        return;
    end
    C = diag(ones(n-1,1),-1);
    C(1,:) = -c(2:end)/c(1);
    r = eig(C);
end

function [b,a,z_d,p_d] = customIIRBand(N,f_low,f_high,fs,iir_type) % z_d & p_d are digital zeros & poles
    T = 1/fs;
    if f_high>=fs/2
        f_high=fs/2-1; %nyquist
    end
    %normalized analog lowpass prototype
    k=(1:N).';
    theta=(2*k-1)*pi/(2*N);
    z_proto=[];
    if iir_type==1 %butterworth
        p_proto=-sin(theta)+1j*cos(theta);
    elseif iir_type==2 %chebyshev type i
        Rp=0.5;
        eps_r=sqrt(10^(Rp/10)-1);
        mu=(1/N)*asinh(1/eps_r);
        p_proto=-sinh(mu)*sin(theta)+1j*cosh(mu)*cos(theta);
    elseif iir_type==3 %chebyshev type ii
        Rp=40;
        eps_s=1/sqrt(10^(Rp/10)-1);
        mu=(1/N)*asinh(1/eps_s);
        p_c1=-sinh(mu)*sin(theta)+1j*cosh(mu)*cos(theta);
        p_proto=1./p_c1;
        for m=1:floor(N/2)
            wz=1/cos((2*m-1)*pi/(2*N));
            z_proto=[z_proto;1j*wz;-1j*wz];
        end
    end
    %freq trans
    if f_low==0
        Wc=(2/T)*tan(pi*f_high/fs); % cutoff freq
        p_a=Wc*p_proto;
        z_a=Wc*z_proto;
        num_inf_zeros=N-length(z_a);
        z_d_inf=-ones(num_inf_zeros,1);
    else 
        W1=(2/T)*tan(pi*f_low/fs);
        W2=(2/T)*tan(pi*f_high/fs);
        W0=sqrt(W1*W2);
        BW=W2-W1;
        %map poles
        p_a=[];
        for idx=1:length(p_proto)
            sp=p_proto(idx);
            disc=sqrt((BW*sp)^2-4*W0^2);
            p_a=[p_a;(BW*sp+disc)/2;(BW*sp-disc)/2];
        end
        %map zeros
        z_a=[];
        for idx=1:length(z_proto)
            sz=z_proto(idx);
            disc=sqrt((BW*sz)^2-4*W0^2);
            z_a=[z_a;(BW*sz+disc)/2;(BW*sz-disc)/2];
        end
        %remaining zeros
        rem_zeros=N-length(z_proto);
        z_a=[z_a;zeros(rem_zeros,1)];
        z_d_inf=-ones(rem_zeros,1);
    end
    %bilinear transform
    p_d=(1+p_a*T/2)./(1-p_a*T/2);
    z_d_fin=(1+z_a*T/2)./(1-z_a*T/2);
    z_d=[z_d_fin;z_d_inf];
    %ensure all digital poles stay inside unit circle
    max_pole_mag = max(abs(p_d));
    if max_pole_mag >= 0.9999
        p_d = p_d * (0.9999/max_pole_mag);
    end
    %expand digital poles and zeros into polynomials
    b=my_poly(z_d);
    a=my_poly(p_d);
    %normalize passband gain
    f_center=(f_low+f_high)/2;
    w_c=2*pi*f_center/fs;
    H_c=abs(sum(b.*exp(-1j*w_c*(0:length(b)-1)))/sum(a.*exp(-1j*w_c*(0:length(a)-1))));
    if H_c>1e-8
        b=b/H_c;
    end
end


function c=my_poly(roots_vec)
    c=1;
    for k=1:length(roots_vec)
        c_next=zeros(1,length(c)+1);
        c_next(1:end-1)=c;
        c_next(2:end)=c_next(2:end)-roots_vec(k)*c;
        c=c_next;
    end
    c=real(c);
end

function analyzeFIRBand(b,a,fs,band_idx)
    order = length(b) - 1; % filter order = number of delay elements in filter
    N_fft = 4096; % sets resolution
    [H_half, f_axis] = my_freqz2(b,a,N_fft,fs);

    mag_dB = 20*log10(abs(H_half) + 1e-12); % magnitude in decibels (add 1e-12 to prevent log(0) errors)
    phase_deg = unwrap(angle(H_half))*(180/pi); % phase in degrees (removes 2pi using unwrap and converts from rad to deg)

    n_idx = 0:order;
    h_imp = b;
    s_step = cumsum(b); % step response how filter reacts to sudden jump from 0 to 1 (cumulative sum of b)

    z = my_roots2(b); %zeros
    p = zeros(order,1); %poles

    figure
    subplot(3,2,1)
    plot(f_axis,mag_dB) % magnitude plot
    grid on; xlabel('Freq (Hz)'); ylabel('Magnitude (dB)');
    title(sprintf('Band %d Magnitude Response (Order = %d)',band_idx,order));
    xlim([0,fs/2]); ylim([-110,10]);

    subplot(3,2,2)
    plot(f_axis,phase_deg) % phase plot
    grid on; xlabel('Freq (Hz)'); ylabel('Phase (degrees)');
    title('Phase Response');
    xlim([0,fs/2]);

    subplot(3,2,3)
    stem(n_idx,h_imp,'filled') % impulse response plot
    grid on; xlabel('Sample (n)'); ylabel('Amplitude');
    title('Impulse Response h[n]');

    subplot(3,2,4)
    stem(n_idx,s_step,'filled') % step response plot
    grid on; xlabel('Sample (n)'); ylabel('Amplitude');
    title('Step Response s[n]');

    subplot(3,2,[5,6]) % pole-zero plot
    theta = linspace(0,2*pi,360);
    plot(cos(theta),sin(theta),'k--','LineWidth',1) % unit circle
    hold on;
    plot(real(z),imag(z),'bo','MarkerSize',6,'LineWidth',1.2) % blue o (zeros)
    plot(real(p),imag(p),'rx','MarkerSize',8,'LineWidth',1.5) % red x (poles)
    hold off; axis equal; grid on;
    xlabel('Real Part'); ylabel('Imaginary Part');
    title(sprintf('Pole-Zero Plot (Order = %d)',order));
    legend('Unit Circle','Zeros','Poles','Location','best'); % adds label to each plot
end

function analyzeIIRBand(b,a,z,p,fs,band_idx)
    order = length(a) - 1; 
    N_fft = 4096; % sets resolution
    [H_half, f_axis] = my_freqz2(b,a,N_fft,fs);

    mag_dB = 20*log10(abs(H_half) + 1e-12); % magnitude in decibels (add 1e-12 to prevent log(0) errors)
    phase_deg = unwrap(angle(H_half))*(180/pi); % phase in degrees (removes 2pi using unwrap and converts from rad to deg)

    L_resp=200;
    imp_x=[1,zeros(1,L_resp-1)];
    stp_x=ones(1,L_resp);
    n_idx = 0:L_resp-1;
    h_imp = my_filter2(b,a,imp_x);
    s_step =my_filter2(b,a,stp_x); % step response 

    figure;
    subplot(3,2,1);
    plot(f_axis,mag_dB); % magnitude plot
    grid on; xlabel('Freq (Hz)'); ylabel('Magnitude (dB)');
    title(sprintf('IIR Band %d Magnitude Response (Order = %d)',band_idx,order));
    xlim([0,fs/2]); ylim([-110,10]);

    subplot(3,2,2);
    plot(f_axis,phase_deg); % phase plot
    grid on; xlabel('Freq (Hz)'); ylabel('Phase (degrees)');
    title('Phase Response');
    xlim([0,fs/2]);

    subplot(3,2,3);
    stem(n_idx,h_imp,'filled'); % impulse response plot
    grid on; xlabel('Sample (n)'); ylabel('Amplitude');
    title('Impulse Response h[n]');

    subplot(3,2,4);
    stem(n_idx,s_step,'filled'); % step response plot
    grid on; xlabel('Sample (n)'); ylabel('Amplitude');
    title('Step Response s[n]');

    subplot(3,2,[5,6]) % pole-zero plot
    theta = linspace(0,2*pi,360);
    plot(cos(theta),sin(theta),'k--','LineWidth',1) % unit circle
    hold on;
    if ~isempty(z),plot(real(z),imag(z),'bo','MarkerSize',6,'LineWidth',1.2); end % blue o (zeros)
    if ~isempty(p),plot(real(p),imag(p),'rx','MarkerSize',8,'LineWidth',1.5);end % red x (poles)
    hold off; axis equal; grid on;
    xlabel('Real Part'); ylabel('Imaginary Part');
    title(sprintf('Pole-Zero Plot (Order = %d)',order));
    legend('Unit Circle','Zeros','Poles','Location','Best'); % adds label to each plot
end

function y=my_filter2(b,a,x)
    N=length(x);
    y=zeros(1,N);
    Nb=length(b);
    Na=length(a);
    b=b/a(1);
    a=a/a(1);

    for n=1:N
        acc=0;
        for k=1:Nb
            if(n-k+1)>=1
                acc=acc+b(k)*x(n-k+1);
            end
        end
        for m=2:Na
            if(n-m+1)>=1
                acc=acc-a(m)*y(n-m+1); 
            end
        end
        y(n)=acc;
     end
end

function [Pxx,f]=my_welch_psd2(x,win_len,overlap,nfft,fs)
    x=x(:).';
    step=win_len-overlap;
    n=0:win_len-1;
    w=0.54-0.46*cos(2*pi*n/(win_len-1));
    U=sum(w.^2);
    
    num_seg=max(1,floor((length(x)-overlap)/step));
    P_acc=zeros(1,nfft);
    
    for k=1:num_seg
        idx_start=(k-1)*step+1;
        seg=x(idx_start:idx_start+win_len-1).*w;
        X_fft=fft(seg,nfft);
        P_acc=P_acc+(abs(X_fft).^2)/(fs*U);
    end
    P_avg=P_acc/num_seg;
    half_idx=floor(nfft/2)+1;
    Pxx=P_avg(1:half_idx);
    Pxx(2:end-1)=2*Pxx(2:end-1);
    f=linspace(0,fs/2,half_idx);
end

function [S,f,t]=my_stft2(x,win_len,overlap,nfft,fs)
    x=x(:).';
    win_len = max(16,round(win_len));
    if length(x) < win_len
        x = [x,zeros(1,win_len - length(x))];
    end
    overlap = min(win_len - 1,max(0,round(overlap)));
    step=win_len-overlap;
    n=0:win_len-1;
    w=0.5-0.5*cos(2*pi*n/(win_len-1));
    
    num_frame=max(1,floor((length(x)-overlap)/step));
    half_idx=floor(nfft/2)+1;
    S=zeros(half_idx,num_frame);
    t=zeros(1,num_frame);
    
    for k=1:num_frame
        idx_start=(k-1)*step+1;
        frame=x(idx_start:idx_start+win_len-1).*w;
        X_fft=fft(frame,nfft);
        S(:,k)=X_fft(1:half_idx);
        t(k)=(idx_start+win_len/2-1)/fs;
    end
    f=linspace(0,fs/2,half_idx);
end
