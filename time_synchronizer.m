function [time_sync,tao] = time_synchronizer(signal,OF,typeof,debugLevel)
    arguments
        signal
        OF
        typeof {mustBeMember(typeof,["gardner","early-late"])}
        debugLevel(1,1) = 0;
    end
    Ki=0.00002;
    Kp=0.004;
    N = length(signal);
    time_sync=zeros(N/OF,1);
    integrate=0;indx=1;sigma=1;T=OF;tao=0;
    integrate_log=zeros(N/OF,1);
    error_log=zeros(N/OF,1);
    loop_log=zeros(N/OF,1);
    est_delay_log=zeros(N/OF,1);
    if typeof=="gardner"
        T=2*OF;
        indx=2;
    end
    while T < N - OF 
        if (T + tao - sigma < 1)
            T = T + OF;
            continue;
        end
        if(T + tao + sigma > N)
            break;
        end
            
        if typeof=="gardner"          % Gardner Detector
            idx_now  = T + tao;
            idx_half = T + tao - (OF/2); 
            idx_prev = T + tao - OF;
            
            val_now  = signal(floor(idx_now)) *(1-(idx_now-floor(idx_now)))  + signal(floor(idx_now)+1) *((idx_now-floor(idx_now)));
            val_half = signal(floor(idx_half))*(1-(idx_half-floor(idx_half))) + signal(floor(idx_half)+1)*((idx_half-floor(idx_half)));
            val_prev = signal(floor(idx_prev))*(1-(idx_prev-floor(idx_prev))) + signal(floor(idx_prev)+1)*((idx_prev-floor(idx_prev)));
            delta_m = real((val_now - val_prev) * conj(val_half));
        elseif typeof =="early-late"    %early-late gate detector
            early_idx = T+tao-sigma;
            late_idx = T+tao+sigma;
            sample_idx = T+tao;
            
            val_early = signal(floor(early_idx))*(1-(early_idx-floor(early_idx)))+signal(floor(early_idx)+1)*((early_idx-floor(early_idx)));
            val_late  = signal(floor(late_idx))*(1-(late_idx-floor(late_idx)))+signal(floor(late_idx)+1)*((late_idx-floor(late_idx)));
            val_now   = signal(floor(sample_idx))*(1-(sample_idx-floor(sample_idx)))+signal(floor(sample_idx)+1)*((sample_idx-floor(sample_idx)));
        
            delta_m = abs(val_early)^2 - abs(val_late)^2;
        end
        integrate = integrate + delta_m * Ki;
        loop_filter=integrate + delta_m*Kp;
        
    
        tao=tao-loop_filter;
        
        if tao>OF
            T=T+OF*floor(tao/OF);
            tao = rem(tao,OF);
        end
        if tao<(-1)
            tao = tao+OF;
            T=T-OF;
        end
    
        %tao = rem(tao-loop_filter+OF,OF);
        
        if T > 0
            time_sync(T/OF) = val_now;%sync and downsample
        end
        indx=indx+1;
        if debugLevel
            integrate_log(indx)=integrate;
            error_log(indx)=delta_m;
            loop_log(indx)=loop_filter;
            est_delay_log(indx)=tao;
        end
    
        T=T+OF;
    end
    
    if debugLevel == 1 
        %% Time Est Loop Error Steady State %%
        figure;
        subplot(2,2,1);
        plot(integrate_log(1:end));
        title("integrate");
        
        subplot(2,2,2);
        plot(loop_log(1:end));
        title("loop");
        
        subplot(2,2,3);
        plot(error_log(1:end));
        title("error");
        
        subplot(2,2,4);
        plot(est_delay_log(1:end));
        title("est delay:");
    end