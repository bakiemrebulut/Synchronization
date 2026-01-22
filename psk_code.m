clc; clear; close all;
%% Initialize Simulation
%  simulation parameters
len = 40000;    % Message Length
M = 8;          % Modulation Index
OF=4;           % Oversampling Factor
plot_s=floor(len*15/20);    %Plot start index
plot_d=OF*40;               %Plot window
debug_level=1;              % Plot details flag

msg =randi([0 M-1],len,1);  % Create (len,1) shaped random numbers
awgn_SNR=20;

%% PSK Modulation
psk_mod = cos(msg*2*pi/M) + 1j*sin(msg*2*pi/M);
% Oversampling
psk_mod_os=zeros(1,len*OF);
for idx=OF:OF:len*OF
    psk_mod_os(idx)=psk_mod((idx)/OF);
end







%% Pulse Shaping - raised-cosine filter
%  Parameters 
beta = 0.4;  % Rolloff factor (0 <= beta <= 1)
span = 10;     % Filter span in symbols
sps = OF;      % Samples per sym6bol

h = rcosdesign_custom(beta, span, sps, 'sqrt',debug_level); 

psk_mod_shaped= conv(psk_mod_os,h,'same');

%% Adding Time Delay
%shift the time delay step
delay= randi([0,OF-1]);
psk_mod_shaped_delay = zeros(size(psk_mod_shaped));
psk_mod_shaped_delay(delay+1:end) = psk_mod_shaped(1:end-delay);

%% Phase Shifting
phase_shift= rand*2*pi-pi;
psk_mod_shaped_delay_phase = psk_mod_shaped_delay * exp(1j*phase_shift); 

%% Adding AWGN Noise
received_signal = awgn(psk_mod_shaped_delay_phase,awgn_SNR);

%% Match Filter
% apply match filter with known conten of received signal. It is rcos
% function. We should apply h(-t) but h function is symmetric and no need
% mirror the function.
matched = conv(received_signal,h,'same');

%% Time Synchronization
[time_sync,tao] = time_synchronizer(matched,OF,"gardner",debug_level);

%% Costas Loop
% error function 1 - real* imag ;
% error function 2 - sign(real)*imag - sign(imag)*real ;
% error function 3 - angle - ideal_angle ;
[phase_sync,phase] = costas_loop(time_sync,M,debug_level);
%[phase_sync,phase] = mthpower_loop(time_sync,M,4,debug_level);

%% PSK Demodulation
rx_phase = angle(phase_sync);
demod_raw=rx_phase * M/2/pi;
recovps_sync=mod(round(demod_raw),M);

%% Error Calculation
[numerrs_pskc,percentage_of_errorc] = symerr(msg,recovps_sync);
if debug_level
    figure;plot(msg-recovps_sync);
end
if percentage_of_errorc>.1
    psk_code
    return;
end
%% Report
fprintf('Modulation Level:\t\t%d\n', M);
fprintf('Oversampling Factor:\t%d\n\n', OF);

fprintf('Time Delay:\t\t\t\t%d\n', delay);
fprintf('Time Delay Estimation:\t%.2f \n\n', tao);

fprintf('Phase Shift:\t\t\t%.2f degree\n', phase_shift*180/pi);
fprintf('Phase Shift Estimation:\t%.2f degree\n\n', phase*180/pi);
fprintf('Phase Shift Error:\t\t%.2f degree\n\n', (phase_shift-phase)*180/pi);


fprintf('Percentage of Demodulation Error: %.4f %% \n', percentage_of_errorc*100);

if debug_level
%% Synchronization vs Modulated Signal
figure;
subplot(2,2,1);
plot(1:plot_d,angle(received_signal (plot_s:plot_s+plot_d-1)));hold on;
stem(1:plot_d,angle(psk_mod_os(plot_s:plot_s+plot_d-1)));hold on;
legend('angle of time sync','angle of modulated ');
title("Received VS Modulated");

subplot(2,2,3);
plot(1:plot_d,angle(matched (plot_s:plot_s+plot_d-1)));hold on;
stem(1:plot_d,angle(psk_mod_os(plot_s:plot_s+plot_d-1)));hold on;
legend('angle of time sync','angle of modulated ');
title("Matched VS Modulated");

subplot(2,2,2);
plot(1:plot_d/OF,angle(time_sync (plot_s/OF:plot_s/OF+plot_d/OF-1)));hold on;
stem(1:plot_d/OF,angle(psk_mod(plot_s/OF:plot_s/OF+plot_d/OF-1)));hold on;
legend('angle of time sync','angle of modulated ');
title("Time Sync VS Modulated");

subplot(2,2,4);
plot(1:plot_d/OF,angle(phase_sync(plot_s/OF:plot_s/OF+plot_d/OF-1)));hold on;
stem(1:plot_d/OF,angle(psk_mod(plot_s/OF:plot_s/OF+plot_d/OF-1)));hold on;
legend('angle of costas','angle of modulated ');
title("costas vs modulated");


%% Pulse Shape
figure;
subplot(2,2,1);
plot(1:(plot_d-1)+1,real(psk_mod_shaped((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
stem(1:(plot_d-1)+1,real(psk_mod_os((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
legend('real','real of modulated os');
title("Shaped vs Modulated");
subplot(2,2,2);
plot(1:(plot_d-1)+1,imag(psk_mod_shaped((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
stem(1:(plot_d-1)+1,imag(psk_mod_os((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
legend('imag','imag of modulated os');
title("Shaped vs Modulated");
subplot(2,2,3);
plot(1:(plot_d-1)+1,abs(psk_mod_shaped((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
stem(1:(plot_d-1)+1,abs(psk_mod_os((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
legend('abs','abs of modulated os');
title("Shaped vs Modulated");
subplot(2,2,4);
plot(1:(plot_d-1)+1,angle(psk_mod_shaped((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
stem(1:(plot_d-1)+1,angle(psk_mod_os((plot_s)+1:(plot_s+plot_d-1)+1)));hold on;
legend('angle','angle of modulated os');
title("Shaped vs Modulated");

%% Generated/modulated/demodulated
figure;
subplot(3,2,1);
stem(1:plot_d/OF,msg(plot_s:plot_s+plot_d/OF-1));hold on;
title("Random Generated Bits");

subplot(3,2,2);
%plot(abs(psk_mod(plot_s:plot_s+plot_d-1)));hold on; =1
stem(1:plot_d/OF,angle(psk_mod(plot_s:plot_s+plot_d/OF-1)));hold on;
title("Phase of PSK Modulated");

subplot(3,2,3);
stem(1:plot_d/OF,recovps_sync(plot_s:plot_s+plot_d/OF-1));hold on;
title("Demodulated");

subplot(3,2,4);
stem(1:plot_d/OF,abs(psk_mod(plot_s:plot_s+plot_d/OF-1)));hold on;
title("Abs of Modulated and Oversampled");

subplot(3,2,6);
stem(1:(plot_d/OF-1)*OF+1,angle(psk_mod_os((plot_s)*OF+1:(plot_s+plot_d/OF-1)*OF+1)));
title("Phase of Modulated and Oversampled");

   
%% Channel Impact and Noise 
figure;
subplot(4,1,1);
plot(1:(plot_d-1)*OF+1,real(psk_mod_shaped((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,real(psk_mod_shaped_delay((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
stem(1:(plot_d-1)*OF+1,real(psk_mod_os((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));
legend('Shaped','Delayed');%,'Phase Shifted','Noise Added');
title("Real Parts");

subplot(4,1,2);
plot(1:(plot_d-1)*OF+1,imag(psk_mod_shaped((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,imag(psk_mod_shaped_delay((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
stem(1:(plot_d-1)*OF+1,imag(psk_mod_os((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));
legend('Shaped','Delayed');%,'Phase Shifted','Noise Added');
title("Imaginary Parts");

subplot(4,1,3);
plot(1:(plot_d-1)*OF+1,abs(psk_mod_shaped_delay((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,abs(psk_mod_shaped_delay_phase((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,abs(received_signal((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
stem(1:(plot_d-1)*OF+1,abs(psk_mod_os((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));
legend('Delayed','Phase Shifted','Noise Added');
title("Absolute");

subplot(4,1,4);
plot(1:(plot_d-1)*OF+1,angle(psk_mod_shaped_delay((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,angle(psk_mod_shaped_delay_phase((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
plot(1:(plot_d-1)*OF+1,angle(received_signal((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));hold on;
stem(1:(plot_d-1)*OF+1,angle(psk_mod_os((plot_s)*OF+1:(plot_s+plot_d-1)*OF+1)));
legend('Delayed','Phase Shifted','Noise Added');
title("Angle");

%% polarplot summary
figure;
subplot(2,5,1);
polarplot(psk_mod,"o"); 
title("modulated");

subplot(2,5,2);
polarplot(psk_mod_os,"o"); 
title("oversampled");

subplot(2,5,3);
polarplot(psk_mod_shaped,"o"); 
title("Pulse Shaped");

subplot(2,5,4);
polarplot(psk_mod_shaped_delay,"o"); 
title("Delayed");

subplot(2,5,5);
polarplot(psk_mod_shaped_delay_phase,"o"); 
title("Phase Shifted: "+num2str(phase_shift*180/pi)+" deg");

subplot(2,5,6);
polarplot(received_signal,"o"); 
title("Noise Added");  

subplot(2,5,7);
polarplot(matched,"o"); 
title("matched"); 

subplot(2,5,8);
polarplot(time_sync,"o"); 
title("Time Sync");

subplot(2,5,9);
polarplot(phase_sync,"o"); 
title("costas out");
end


%% Reference: 
% https://wirelesspi.com/non-data-aided-carrier-phase-estimation/
% https://wirelesspi.com/resolving-phase-ambiguity-through-unique-word-and-differential-encoding-and-decoding/
% https://wirelesspi.com/what-is-carrier-phase-offset-and-how-it-affects-the-symbol-detection/
% https://www.mathworks.com/matlabcentral/fileexchange/48807-costas-receiver

% https://www.mathworks.com/help/comm/ug/digital-baseband-modulation.html
% https://pysdr.org/content/digital_modulation.html
% https://pysdr.org/content/pulse_shaping.html
