%% Part.1
clear; clc; close all;

% 1. ECG Signal & Filter Specifications
fs = 360;           % sampling freq                                                                                                                                       
f_hp = 0.5;         % HPF cutoff (breathing removal)
f_notch = 50;       % notch centre freq (power hum removal)
bw_notch = 2;       % notch band width
f_lp = 100;         % LPF cutoff (muscle sound removal)
Rp_max = 0.5;       % max passband ripple (dB)
As_min = 40;        % min stopband attenuation (dB)

% 2. FIR Window-Based Method
N_fir = 360;        % filter order (latency = 0.5 sec)
M = N_fir/2;
n = 0:N_fir;
w_hp = 2*pi*f_hp/fs;        %normalizing cutoff freq -> rad/sample
w_lp = 2*pi*f_lp/fs;
w_n1 = 2*pi*(f_notch - bw_notch/2)/fs;
w_n2 = 2*pi*(f_notch + bw_notch/2)/fs;

h_ideal = zeros(1,N_fir + 1); %ideal BPF minus(-) Ideal BSF Notch (49 to 51 Hz)
for(k = 1:length(n))
    m = n(k) - M;
    if(m == 0)
        h_bp = (w_lp - w_hp)/pi;
        h_bs = (w_n2 - w_n1)/pi;
        h_ideal(k) = h_bp - h_bs;
    else
        h_bp = (sin(w_lp*m) - sin(w_hp*m))/(pi*m);
        h_bs = (sin(w_n2*m) - sin(w_n1*m))/(pi*m);
        h_ideal(k) = h_bp - h_bs;
    end
end

w_hamming = 0.54 - 0.46*cos(2*pi*n/N_fir); % hamming window
% windowed fir coefficients
b_fir = h_ideal .* w_hamming;
a_fir = 1;
%normalizing passband gain at 15 Hz to 0 dB (gain = 1)
[H_temp,f_tmp] = my_freqz(b_fir,a_fir,4096,fs);
[~,idx_15] = min(abs(f_tmp - 15));
b_fir = b_fir/abs(H_temp(idx_15));

% 3. Butterworth IIR Filter (bilinear transformation + 2nd order Notch)
[b_hp,a_hp,z_hp,p_hp] = my_butter_2nd(f_hp,fs,'high'); % HPF
[b_lp,a_lp,z_lp,p_lp] = my_butter_2nd(f_lp,fs,'low'); % LPF
w0 = 2*pi*f_notch/fs; %2nd order notch filter at 50 Hz
r_notch = 1 - (pi*bw_notch/fs); % pole radius for 3 dB BW
b_nt = [1,-2*cos(w0),1];
a_nt = [1,-2*r_notch*cos(w0),r_notch^2];
% normalize notch DC gain to 1
b_nt = b_nt*(sum(a_nt)/sum(b_nt));
z_nt = [exp(1j*w0);exp(-1j*w0)];
p_nt = [r_notch*exp(1j*w0);r_notch*exp(-1j*w0)];

b_iir = my_conv(my_conv(b_hp,b_lp),b_nt);
a_iir = my_conv(my_conv(a_hp,a_lp),a_nt);
z_iir = [z_hp;z_lp;z_nt];
p_iir = [p_hp;p_lp;p_nt];

% 4. Display Filter Coefficients
fprintf('==============================================================\n');
fprintf('DESIGN 1: FIR WINDOW-BASED FILTER (Order N = %d)\n',N_fir);
fprintf('First 10 symmetric coefficients b_fir(1:10):\n');
disp(b_fir(1:10));
fprintf('Center coefficient b_fir(%d) = %.6f\n',M+1,b_fir(M+1));
fprintf('==============================================================\n');
fprintf('DESIGN 2: IIR BUTTERWORTH + NOTCH CASCADE (Total Order = %d)\n',length(a_iir)-1);
fprintf('Numerator coefficients (b_iir):\n');disp(b_iir);
fprintf('Denominator coefficients (a_iir):\n');disp(a_iir);

% 5. Frequency Impulse Step & Zero Analysis
N_fft = 1024; % 2^10 for an accurate graph
[H_fir,f_axis] = my_freqz(b_fir,a_fir,N_fft,fs);
[H_iir,~] = my_freqz(b_iir,a_iir,N_fft,fs);

L_resp = 500; 
% impulse response
[imp_fir,n_resp] = my_impz(b_fir,a_fir,L_resp);
[imp_iir,~] = my_impz(b_iir,a_iir,L_resp);
%step response
stp_fir = my_stepz(b_fir,a_fir,L_resp); 
stp_iir = my_stepz(b_iir,a_iir,L_resp); 

z_fir = my_roots(b_fir);
p_fir = zeros(length(z_fir),1);

% 6. Plotting Results
figure % magnitude & phase responses
subplot(2,2,1)
plot(f_axis,20*log10(abs(H_fir) + 1e-12)); grid on;
title('FIR (Hamming, N = 360) - Magnitude Response');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
xlim([0 180]); ylim([-80 5]);

subplot(2,2,2)
plot(f_axis,20*log10(abs(H_iir) + 1e-12)); grid on;
title('IIR Butterworth + Notch (Order 6) - Magnitude Response');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
xlim([0 180]); ylim([-80 5]);

subplot(2,2,3)
plot(f_axis,unwrap(angle(H_fir))*180/pi); grid on;
title('FIR (Hamming, N = 360) - Unwrapped Phase Response');
xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');
xlim([0 180]);

subplot(2,2,4)
plot(f_axis,unwrap(angle(H_iir))*180/pi); grid on;
title('IIR Butterworth + Notch (Order 6)  - Unwrapped Phase Response');
xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');
xlim([0 180]);

figure % impulse & step responses
t_resp = n_resp/fs; 
subplot(2,2,1)
stem(t_resp,imp_fir); grid on;
title('FIR - Impulse Response h(n)');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2,2,2)
stem(t_resp,imp_iir); grid on;
title('IIR - Impulse Response h(n)');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2,2,3)
stem(t_resp,stp_fir); grid on;
title('FIR - Step Response s(n)');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2,2,4)
stem(t_resp,stp_iir); grid on;
title('IIR - Step Response s(n)');
xlabel('Time (s)');
ylabel('Amplitude');

figure % pole-zero diagram
subplot(1,2,1)
my_zplane(z_fir,p_fir,'FIR (Hamming, N = 360) - Pole-Zero Plot');

subplot(1,2,2)
my_zplane(z_iir,p_iir,'IIR Butterworth + Notch - Pole-Zero Plot');


% Helper Functions bcz built-in not allowed (T-T)

function [b,a,z_d,p_d] = my_butter_2nd(fc,fs,ftype) % z_d & p_d are digital zeros & poles
    T = 1/fs;
    wcut = (2/T)*tan(pi*fc/fs); % cutoff freq
    p_a = wcut*[exp(1j*3*pi/4);exp(1j*5*pi/4)]; % normalized analog poles
    if(strcmpi(ftype,'low'))
        p_d = (1 + p_a*T/2)./(1 - p_a*T/2);
        z_d = [-1;-1];
        b = [1,2,1];
        a = real([1,-(p_d(1)+p_d(2)),p_d(1)*p_d(2)]);
        K = sum(a)/sum(b); % normalize DC gain (z = 1) to 1
        b = b*K;
    elseif strcmpi(ftype,'high') % LPF to HPF s -> (wcut^2)/2
        p_a_hp = (wcut^2)./p_a;
        p_d = (1 + p_a_hp*T/2)./(1 - p_a_hp*T/2);
        z_d = [1;1];
        b = [1,-2,1];
        a = real([1,-(p_d(1)+p_d(2)),p_d(1)*p_d(2)]);
        K = (a(1) - a(2) + a(3))/(b(1) - b(2) + b(3)) ; % normalize Nyquist gain (z = -1) to 1
        b = b*K;
    end
end

function c = my_conv(u,v) 
    Nu = length(u);
    Nv = length(v);
    c = zeros(1,Nu+Nv-1);
    for(i = 1 : Nu)
        for(j = 1:Nv)
            c(i + j - 1) = c(i + j - 1) + u(i)*v(j);
        end
    end
end

function [H,f] = my_freqz(b,a,N,fs) % DTFT freq response [0,fs/2] 
    f = linspace(0,fs/2,N);
    w = 2*pi*f/fs;
    H = zeros(1,N);
    for(k = 1:N)
        z_inv = exp(-1j*w(k)*(0:length(b)-1));
        numerator = sum(b.*z_inv);
        z_inv_a = exp(-1j*w(k)*(0:length(a)-1));
        denom = sum(a.*z_inv_a);
        H(k) = numerator/denom;
    end
end

function [h,n] = my_impz(b,a,L) % direct form I difference equation solver for impulse input
    x = zeros(1,L);
    x(1) = 1;
    h = my_filter(b,a,x);
    n = 0:L-1;
end

function s = my_stepz(b,a,L) % direct form I difference equation solver for step input
    x = ones(1,L);
    s = my_filter(b,a,x);
end

function y = my_filter(b,a,x) % causal filter diff equ. implementation
    N = length(x);
    y =zeros(1,N);
    Nb = length(b);
    Na = length(a);
    b = b/a(1);
    a = a/a(1);
    for(n = 1:N)
        acc = 0;
        for(k = 1:Nb)
            if((n - k + 1) >= 1)
                acc = acc + b(k)*x(n - k + 1);
            end
        end
        for(m = 2:Na)
            if((n - m + 1) >= 1)
                acc = acc - a(m)*y(n - m + 1);
            end
        end
        y(n) = acc;
    end
end

function r = my_roots(c) % uses companion matrix eigenvalues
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

function my_zplane(z,p,plot_title) % pole-zero plot with unit circle
    theta = linspace(0,2*pi,400);
    plot(cos(theta),sin(theta),'k--','LineWidth',1); hold on;
    plot([-1.3 1.3],[0 0],'k:','LineWidth',0.8);
    plot([0 0],[-1.3 1.3],'k:','LineWidth',0.8);
    if(~isempty(z))
        plot(real(z),imag(z),'bo','MarkerSize',7,'LineWidth',1.5);
    end
    if(~isempty(p))
        plot(real(p),imag(p),'rx','MarkerSize',8,'LineWidth',1.5);
    end
    axis equal; grid on;
    xlim([-1.3 1.3]); ylim([-1.3 1.3]);
    title(plot_title);
    xlabel('Real Part'); ylabel('Imaginary Part');
    legend('Unit Circle','','','Zeros','Poles','Location','best');
end