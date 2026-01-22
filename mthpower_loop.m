function [phase_sync,phase]=mthpower_loop(signal,M,m,debugLevel)
    phase = 0;
    integrate = 0;
    if M==2
        Kp = 0.001;
        Ki = 0.000001;
    elseif M==4
        Kp = 0.0025;
        Ki = 0.0000025; 
    elseif M>=8
        Kp = 0.003;
        Ki = 0.000002;
    end

    N = length(signal);    
    phase_log=zeros(N,1);
    phase_log2=zeros(N,1);
    phase_log3=zeros(N,1);
    indx=1;
    error=1;
    while indx<N 
        out = signal(indx) * exp(-1j*phase) ;

        error = angle(out^m) /m;
    
        integrate = integrate + Ki*error;
        phase       =  phase + integrate + Kp*error;
        if debugLevel
            phase_log(indx)  = phase;
            phase_log2(indx) = error;
            phase_log3(indx) = integrate;
        end
        indx=indx+1;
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