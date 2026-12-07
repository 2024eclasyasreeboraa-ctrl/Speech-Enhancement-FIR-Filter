
% BEC504 - DSP Experiential Learning
% Question 12: Speech Enhancement Using FIR Band-Pass Filter

clc;
clear;
close all;

%% (a) Load Speech Signal and Analyze Frequency Range

[x, Fs] = audioread('speech.wav');

x = x(:,1);                    % Convert stereo to mono
x = x / max(abs(x));           % Normalize amplitude

L = length(x);
t = (0:L-1)/Fs;

NFFT = 2^nextpow2(L);
X_fft = fft(x,NFFT);

f = Fs/2 * linspace(0,1,NFFT/2+1);
X_mag = abs(X_fft(1:NFFT/2+1))/L;

f_low = 300;
f_high = 3400;

fprintf('\n--- PART (a) ---\n');
fprintf('Sampling Frequency = %d Hz\n',Fs);
fprintf('Signal Duration = %.2f seconds\n',L/Fs);
fprintf('Useful Speech Range = %d to %d Hz\n',f_low,f_high);

%% (b) Design FIR Band-Pass Filter using Hamming Window

M = 101;
N = M-1;

Wn = [f_low f_high]/(Fs/2);

h = fir1(N,Wn,'bandpass',hamming(M));

fprintf('\n--- PART (b) ---\n');
fprintf('Filter Length = %d\n',M);
fprintf('Filter Order = %d\n',N);
fprintf('Normalized Cutoff Frequencies = %.4f, %.4f\n',Wn);

%% (c) Manual Calculation using Window Method

M_man = 5;
N_man = M_man-1;

% Normalized angular cutoff frequencies
w1 = 2*pi*f_low/Fs;
w2 = 2*pi*f_high/Fs;

% Centered sample indices
n = -(N_man/2):(N_man/2);

% Ideal band-pass impulse response
hd = zeros(1,M_man);

for i = 1:M_man
    if n(i)==0
        hd(i) = (w2-w1)/pi;
    else
        hd(i) = (sin(w2*n(i))-sin(w1*n(i)))/(pi*n(i));
    end
end

% Hamming window
w = 0.54 + 0.46*cos(2*pi*n/N_man);

% Actual FIR coefficients
h_man = hd .* w;

fprintf('\n--- PART (c): MANUAL CALCULATION ---\n');

fprintf('Sample indices n:\n');
disp(n);

fprintf('Ideal impulse response hd(n):\n');
disp(hd);

fprintf('Hamming window w(n):\n');
disp(w);

fprintf('Final FIR coefficients h(n):\n');
disp(h_man);

% Select six input samples around 1 second
start_idx = round(Fs)+1;

x_man = x(start_idx:start_idx+5)';

fprintf('Input samples:\n');
disp(x_man);

% Manual FIR difference equation
y_loop = zeros(1,length(x_man));

for i = 1:length(x_man)
    for k = 1:M_man
        if (i-k+1)>=1
            y_loop(i) = y_loop(i) + ...
                h_man(k)*x_man(i-k+1);
        end
    end
end

% MATLAB built-in filter
y_builtin = filter(h_man,1,x_man);

fprintf('Manual output:\n');
disp(y_loop);

fprintf('MATLAB filter output:\n');
disp(y_builtin);

fprintf('Maximum difference = %.10f\n', ...
    max(abs(y_loop-y_builtin)));

%% (d) Filter Full Speech Signal

y = filter(h,1,x);

audiowrite('enhanced_speech.wav', ...
    y/max(abs(y)),Fs);

Y_fft = fft(y,NFFT);
Y_mag = abs(Y_fft(1:NFFT/2+1))/L;

% Time-domain comparison
figure('Name','Time-Domain Comparison');

subplot(2,1,1);
plot(t,x,'r');
grid on;
title('Original Speech Waveform x(n)');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2,1,2);
plot(t,y,'b');
grid on;
title('Enhanced Speech Waveform y(n)');
xlabel('Time (s)');
ylabel('Amplitude');

saveas(gcf,'fig1_waveform_comparison.png');

% Frequency-domain comparison
figure('Name','Spectral Comparison');

subplot(2,1,1);
plot(f,20*log10(X_mag+eps),'r');
grid on;
xlim([0 Fs/2]);
ylim([-120 0]);
xline(f_low,'--k','300 Hz');
xline(f_high,'--k','3400 Hz');
title('Original Speech Magnitude Spectrum');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');

subplot(2,1,2);
plot(f,20*log10(Y_mag+eps),'b');
grid on;
xlim([0 Fs/2]);
ylim([-120 0]);
xline(f_low,'--k','300 Hz');
xline(f_high,'--k','3400 Hz');
title('Filtered Speech Magnitude Spectrum');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');

saveas(gcf,'fig2_spectrum_comparison.png');

%% (e) Effect of Filter Order

orders = [30 100 300];
colors = {'r','b','g'};

figure('Name','Filter Order Comparison');

fprintf('\n--- PART (e) ---\n');
fprintf('Order\tLength\tDelay(samples)\tDelay(ms)\n');

for i = 1:length(orders)

    Ni = orders(i);
    Mi = Ni+1;

    bi = fir1(Ni,Wn,'bandpass',hamming(Mi));

    [Hi,fi] = freqz(bi,1,2048,Fs);

    subplot(2,1,1);
    hold on;
    plot(fi,20*log10(abs(Hi)+eps),colors{i});

    subplot(2,1,2);
    hold on;
    plot(fi,unwrap(angle(Hi)),colors{i});

    delay_samp = Ni/2;
    delay_ms = (delay_samp/Fs)*1000;

    fprintf('%d\t%d\t%.1f\t\t%.3f\n', ...
        Ni,Mi,delay_samp,delay_ms);

end

subplot(2,1,1);
grid on;
xlim([0 Fs/2]);
ylim([-100 5]);
title('Magnitude Response vs Filter Order');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
legend('Order 30','Order 100','Order 300');

subplot(2,1,2);
grid on;
title('Phase Response vs Filter Order');
xlabel('Frequency (Hz)');
ylabel('Phase (radians)');
legend('Order 30','Order 100','Order 300');

saveas(gcf,'fig3_filter_order_comparison.png');
