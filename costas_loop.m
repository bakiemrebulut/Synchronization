function [phase_sync,phase]=costas_loop(signal,M,debugLevel)
    phase = 0;
    costas_integrate = 0;
    if M==2
        costas_Kp = 0.001;
        costas_Ki = 0.000001;
    elseif M==4
        costas_Kp = 0.0025;
        costas_Ki = 0.0000025; 
    elseif M>=8
        costas_Kp = 0.003;
        costas_Ki = 0.000002;
    end

    N = length(signal);    
    costas_out = zeros(N,1);
    phase_log=zeros(N,1);
    phase_log2=zeros(N,1);
    phase_log3=zeros(N,1);
    i_costas=1;
    error=1;
    while i_costas<N 
        costas_out(i_costas) = signal(i_costas) * exp(-1j*phase) ;
        if M==2                                                                 %costas loop focused on relation of 2 components that has 90 deg.phase difference
            error = real(costas_out(i_costas)) * imag(costas_out(i_costas)) ;   % because imaginary part should be zero
                                                                                % when costas sync, error to be zero
        elseif M == 4 || M==16 %QAM                                                         % https://pysdr.org/content/sync.html#fine-frequency-synchronization
            error = (sign(real(costas_out(i_costas))) * imag(costas_out(i_costas))) - ...   % one of real or imaginary part should be zero
                    (sign(imag(costas_out(i_costas))) * real(costas_out(i_costas)));        % so we are subtract these 2 functions
        elseif M == 8
            angle_costas=angle(costas_out(i_costas));                       % like decision directed
            ideal_theta = round(angle_costas * M / (2*pi)) * (2*pi / M);    % 
            error = angle_costas-ideal_theta;
        end
    
        costas_integrate = costas_integrate + costas_Ki*error;
        phase            = phase + costas_integrate + costas_Kp*error;
        if debugLevel
            phase_log(i_costas)  = phase;
            phase_log2(i_costas) = error;
            phase_log3(i_costas) = costas_integrate;
        end
        i_costas=i_costas+1;
    end
    
    phase_sync=signal* exp(-1j*phase) ;
    
    if debugLevel==1
        %% COSTAS LOOP Error Steady State %%
        figure;
        subplot(3,1,1);plot(phase_log);
        title("phase_log");
        subplot(3,1,2);plot(phase_log2);
        title("error");
        subplot(3,1,3);plot(phase_log3);
        title("integrate");
    end