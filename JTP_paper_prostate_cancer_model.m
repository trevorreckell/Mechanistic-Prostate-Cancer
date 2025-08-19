
function [out] =  fitting_androgen_model_1_additional_param

global ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 timesthishasrun tf3 error_method weight change_androgen Whenfittingstopped LIST
%{
    This file uses model 1 and fits based off of drug level, takes the patients
    numbers from variable LIST and performs parameter
    estimation using fmincon. Parameters are stored for each patient in p#.mat, and for
    every patient in par_all.mat.

    Parameter estimation can be done for one_pop,two_pop,portz,and hirata models.

    Created by Javier Baez 2016
    Modified by Trevor Reckell, Kyle Nguyen, and Tin Phan 2019
%}
%{
    %%%%%%%%%%%%%%%% FEATURES %%%%%%%%%%%%%%%%
    Optimset: options ~ Line 38
    Number of fitting cycles: n ~ Line 43
    Model name: yy, ~ Line 34
    List of patients: List, Line ~70-89
    Lower Bounds/Upper Bounds: LB/UB, Line ~150-160
    Initial Parameters: IC, Line ~173
    Show Error Matrix: all_fitting_errors, Line ~315
    Fitting PSA/Androgen Error: Line ~362-372
%}
options = optimset('Algorithm','interior-point','TolX',1e-13,'TolFun',1e-13,'TolCon'...
    ,1e-13,'MaxIter',3000,'MaxFunEvals',4000);
% options = optimset('Algorithm','interior-point','TolX',1e-2,'TolFun',1e-2,'TolCon'...
%     ,1e-2,'MaxIter',20,'MaxFunEvals',20);
change_androgen = 1;% Old model androgen eqn    = 0
% New model with 1 - A/A0   = 1
% New model with A0 - A     = 2
error_method = 1;   % Weighted Exponential      = 0
% MSE                       = 1
% MAE                       = 2
isPlot = 3;         % No Plots                  = 0
% Plot Fitting Only         = 1
% Plot all                  = 3
weight = 2;         % Priotize first cycle      = 1
% Priotize second cycle     = 2
n = 3;              % Number of fitting cycles
model = 'full_androgen_model';
nParams = 12;
%%%%%%%%%%%%%%%%%%%%%%%% Initialization of arrays and variables %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         LIST = [1,6,12,14,15,16,17,19,24,25,28,29,31,32,36,37,39,40,42,44,51,52,54,55,58,60,61,62,63,...
%            64,66,75,77,78,79,83,84,85,87,88,91,93,94,95,96,97,99,100,101,102,104,105,106,107,108,109];

%     LIST = [15 17 19 29 32 54 60 75 79 101]; % patient numbers
%    LIST = [15 17 28 29 75 79];
%     LIST = [1,6,14,15];
%    LIST = [17,19,28,29];
%     LIST = [32,36,37,39];
%     LIST = [51,52,54,55];
%     LIST = [60,62,63,66];
%     LIST = [,75,77,79,93];
%     LIST = [100,105];
%17 next fit to day 1201
LISTD=[15,17,75,100];
fitstopped=[1075,1593,918,992];
LISTD=15;
fitstopped=520;
[numRowslstd,numColslstd] = size(LISTD);
for runner=1:1:numColslstd
    LIST=LISTD(1,runner)
Whenfittingstopped=fitstopped(1,runner);
%14, 1153,    15, 837,     29, 1115,     55, 835,     33,613    37,1083
%28, 931      79, 742      50, 938      1,665       93,917      39,742
%77,735        106,1029    58,931       6,1140      28,931  52,683


%LIST = [1, 15, 17, 28, 29, 37, 39, 50, 55, 60, 63, 77, 79, 93];
%1, 13, 14, 15, 17, 28, 29, 30 37, 39, 44, 46, 50, 55, 58, 60, 61, 63, 64, 66, 77, 79, 91, 93

%          LIST = [6,15,28,37,55,60,77,79]; %66
%       LIST = [6, 12, 14, 15, 19, 28, 29, 36, 37, 39, 40, 54, 55, 58, 60, 64, 66, 77, 78, 79];
totalPatients = length(LIST);              % total number of patients
patients = cell(1,totalPatients);          % creates a cell array to hold patient data
counter = 1;                               % counter for patients and change array
ind = cell(1,totalPatients);               % initializes the index for the S structure
change = ones(1,n+1);                      % vector stores times when treatment changed
par_store = zeros(nParams,totalPatients);  % used to store parameter values for each fit

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
drugs = cell(1,totalPatients);
paramsss = cell(1,totalPatients);
cur_dir = pwd;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%% Creates Structure to store all patient data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ii = LIST
    patient = strcat('patient',num2str(ii));   % Patient with corresp number
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patient,'.txt');  % Complete name of file patient#.txt
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 %   file = strcat(cur_dir,'/Data_62/',patient,'.txt');  % Complete name of file patient#.txt
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    var = load(file);                          % holds variable just loaded
    patients(counter) = {var};                 % stores patient data into cell patients
    x = strcat('a',num2str(counter));          % Creates index for structure S
    ind{counter} = x;                          % puts all indexed in ind cell array
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    patientd = strcat('patientd',num2str(ii));
    drug_file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patientd,'.txt');
    %drug_file = strcat(cur_dir,'/Drug_Data/',patient,'.txt');
    drug_data = load(drug_file);
    drugs(counter) = {drug_data};
    
    %patientparams=strcat('patientparam',num2str(ii));
    %patientpara = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patientparams,'.txt');
    %patientparam = load(patientpara);
    %paramsss(counter) = {patientparam};
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    counter = counter+ 1;                      % increases counter
end
S = cell2struct(patients,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
S_drug = cell2struct(drugs,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%S_param = cell2struct(paramsss,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
all_fitting_errors = [];
%%%%%%%%%%%%%%%%%%%%%%%%%%% Runs the fitting for the selected patients %%%%%%%%%%%%%%%%%%%%%
for i =1:totalPatients
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    Tdrug=[];
    criticaldruglevel=0.0055;
    tdrugcntr=1;
    Ydrug=[];
    indeces=1;
    for h=1:30
        switchequationtime{h} = 10000;
    end
    timesthishasrun=0;
    startedonLEU=1;
    tf2=1;  %t_a in paper
    tf3=1;  %t_b in paper
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    fprintf('Started fitting for patient %d\n',LIST(i))
    name = ['p',num2str(LIST(i))];    % where parameters will be saved
    index = char(ind(i));             % Index to calll specific patients
    patient = S.(index);              % calls specific patient from list S
    t = patient(:,2)+1;               % time vector in days
    psa = patient(:,3);               % psa vector of values
    androgen= patient(:,4);           % androgen vector of value
    cycle_treatment = patient(:,5);
    treatment = patient(:,6);         % treatment vector of values
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CPA daily
    % LEU monthly
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    drug_data = S_drug.(index);
    t_CPA_data = drug_data(:,2)+1;
    t_LEU_data = drug_data(:,2)+1;
    CPA_inj_data = drug_data(:,3);
    LEU_inj_data = drug_data(:,4);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    %{
    for findendoffitperiod=1:1:3000
        if cycle_treatment(findendoffitperiod,1)<=n
        else
            Whenfittingstopped=t(findendoffitperiod,1);
            break
        end
    end
    %}
    
    %%%%%%%%%%%%%%%% Finds periods of on and off treatment %%%%%%%%%%%%%%%%%%%%
    %         jj = 1;
    %         change(1) = 1;                        % Treatment starts at t = 0
    jj = 0;
    for a = 1:length(treatment)
        if a==1
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) - treatment(a-1) ~= 0
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) ~= mod(jj,2) % When treatment change occurs
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        end
    end
    change(jj+1) = length(treatment); % Last day of treatment
    monthly_injection = t;
    
    %% Finds length and corresponding time for each treatment cycle
    %%%%%%%%%%%%%%%%%%%%%% Bounds For Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a = max(androgen);
    b = min(androgen(change(1):change(4)));
   %{
    % Delta            % Delta1             % Delta2
    LB(1) = 0.03;    LB(2) = 0.3;        LB(3) = 0.04;
    UB(1) = 0.09;    UB(2) = 0.7;        UB(3) = 0.32;%0.16
    % Beta1            % a1f              % a2f
    LB(4) = 0.01;     LB(5) = 0.1;       LB(6) = 0.1;
    UB(4) = 0.05;     UB(5) = 0.3;       UB(6) = 0.4;
    % a3f             % gamma1             % gamma2
    LB(7) = 0;        LB(8) = 0.9;        LB(9) = 0.01;
    UB(7) = 2.5;      UB(8) = 7;          UB(9) = 0.1;
    % A0                % u               %a4f
    LB(10) = a-5;      LB(11) = 0;        LB(12)=0.10;
    UB(10) = a+5;      UB(11) = 0;         UB(12)=0.45;
    %}
     
    LB(1)=0.054081320787935;
    UB(1)=0.054081320787935;
    LB(2)=0.699495366811634;
    UB(2)=0.699495366811634;
    LB(3)=0.150737875655673;
    UB(3)=0.150737875655673;
    LB(4)=0.05;
    UB(4)=LB(4);
    LB(5)=0.3;
    UB(5)=LB(5);
    LB(6)=0.4;
    UB(6)=LB(6);
    LB(7)=2.5;
    UB(7)=LB(7);
    LB(8)=0.900009719658392;
    UB(8)=0.900009719658392;
    LB(9)=0.026309062013831;
    UB(9)=0.026309062013831;
    LB(10)=13.041290376464833;
    UB(10)=13.041290376464833;
    LB(11)=0;
    UB(11)=0;
    LB(12)=0.45;
    UB(12)=LB(12);
    %}
    x0 = 0; %collects init cond in a column vector (u1,u2)
    a0 = [androgen(1); 0; 0]; %(A, u1, u2,)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% Optimization Step %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    IC = LB; % initial parameter values
    [params,~] = fmincon(@(params)objective(params,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)...
        ,IC,[],[],[],[],LB,UB,[],options); % Finds optimized parameters
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a1ff=params(5);
    a2ff=params(6);
    a3ff=params(7);
    a4ff=params(12);
    
    tint = t(1:change(n+1));
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [T1_test,Y1_test] = run_model(params,tint,change,x0,a0,n,model,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    result = [T1_test,Y1_test];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Save Parameter Values %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ANDROGEN_params = params;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%% Calculate Average Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    fitting_error = objective(params,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    all_fitting_errors = [all_fitting_errors; LIST(i) fitting_error];
    fprintf('Finished fitting for patient %d\n',LIST(i))
end
average_fitting_error = sum(all_fitting_errors(:,2))/length(all_fitting_errors(:,2));
all_fitting_errors = [all_fitting_errors; -1 average_fitting_error];
fprintf('Average androgen fitting error: %d \n',average_fitting_error);

Fitting_PSA_model_1
forecasting_model_1

end
end

%%
%%%%%%%%%%%%%%%%%  Minimizes the Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [err]= objective(params,and_data,tdata,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
global error_method weight
%{
     This function serves as the objective function that fmincon uses to find
     optimal parameter values.
     params  =  vector of parameters to fit
     psadata =  psa data
     change  =  vecotor that with the time steps at which treatmet is switched
     tdata   =  time data
     n       =  the number of periods of treatment to fit
%}
and_data = and_data(change(1):change(n+1));

x0 = 0;
a0 = [and_data(1); 0; 0;];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[T1run,Y1run] = run_model(params,tdata,change,x0,a0,n,model,and_data,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if error_method == 0
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Weighted Exponential %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if n==2
        n_first_cycle = n;
        n_second_cycle = n+1;
    elseif n==4
        n_first_cycle = n-1;
        n_second_cycle = n+1;
    end
    
    train_first_cycle = tdata(change(n_first_cycle));
    timeF_first_cycle = tdata(1:change(n_first_cycle));
    
    train_second_cycle = tdata(change(n_second_cycle));
    timeF_second_cycle = tdata(change(n_first_cycle)+1:change(n_second_cycle));
    
    alpha_exponent_1 = 0.01;
    alpha_exponent_2 = 0.01;
    if weight == 1
        weight_first_cycle = 0.7;
        weight_second_cycle = 0.3;
    elseif weight == 2
        weight_first_cycle = 0.3;
        weight_second_cycle = 0.7;
    end
    
    
    % PSA = Y1run(:,4);
    % errp_first_cycle = sum((PSA(1:change(n))-psadata(1:change(n))).^2.*exp(-alpha_exponent_1*(ones(change(n),1)*train_first_cycle - timeF_first_cycle)))/length(PSA(1:change(n)));
    % errp_second_cycle = sum((PSA(change(n)+1:change(n+1))-psadata(change(n)+1:change(n+1))).^2.*exp(-alpha_exponent_2*(ones(change(n+1)-change(n),1)*train_second_cycle - timeF_second_cycle)))/length(PSA(change(n)+1:change(n+1)));
    % errp = weight_first_cycle*errp_first_cycle + weight_second_cycle*errp_second_cycle;
    
    AND = Y1run(:,1);
    erra_first_cycle = sum((AND(1:change(n_first_cycle))-and_data(1:change(n_first_cycle))).^2.*exp(-alpha_exponent_1*(ones(change(n_first_cycle),1)*train_first_cycle - timeF_first_cycle)))/length(AND(1:change(n_first_cycle)));
    erra_second_cycle = sum((AND(change(n_first_cycle)+1:change(n_second_cycle))-and_data(change(n_first_cycle)+1:change(n_second_cycle))).^2.*exp(-alpha_exponent_2*(ones(change(n_second_cycle)-change(n_first_cycle),1)*train_second_cycle - timeF_second_cycle)))/length(AND(change(n_first_cycle)+1:change(n_second_cycle)));
    erra = weight_first_cycle*erra_first_cycle + weight_second_cycle*erra_second_cycle;
    
    
elseif error_method == 1
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% MSE %%%%%%%%%%%%%%%%%%%%%%%%%%%
    tint = tdata(change(1):change(n+1));
    
    [t_data_indices, t_indices] = indices_finder(tint,T1run);
    
    AND = Y1run(t_indices,1);
    and_data = and_data(t_data_indices);
    erra = sum((real(AND)-and_data).^2)/length(AND);
end
err = erra;             %             err = errp + erra;
end
%%%%%%%%%%%%%%%%  Runs the Model and Generates synthetic data %%%%%%%%%%%%
function [t,y] = run_model(params,tdata,change,x0,a0,n,model,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 timesthishasrun
y = [];                                     % Initial vector for solution
t = [];
y_D=[];
t_D=[];
%tint = tdata(change(n+1));                   % Time interval to run solution
monthly_index = 1;
int_monthly_index = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake = 1:1:tdata(change(n+1));
change_monthly_intake = monthly_injection(change(1):change(n+1));
monthly_injection_D=monthly_injection;
change_D=change;
tdata_D=tdata;
monthly_index_D = 1;
int_monthly_index_D = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake_D = 1:1:tdata_D(change_D(n+1));
% change_monthly_intake_D = monthly_injection_D(change_D(1):change_D(n+1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% change_monthly_intake_D = monthly_injection_D(change_D(1):change_D(n+1));
% monthly_injection_D=monthly_injection;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%%% This first set ode and conditional statements is simply to find
%%% where the f2 should switch from one equation to the other based on
%%% the critical drug level

if timesthishasrun<50
    for k = 1:n
        tspan_D = tdata_D(change_D(k)):1:(tdata_D(change_D(k+1))-1);
        u = 1 - mod(k,2);
        params(11) = u;
        if u == 0
            %if k == 1
            %x0(2) = x0(2) + 100;
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     x0(1) = x0(1) + 7.5; %u2
                %
                %                     monthly_index_D = monthly_index_D + 1;
                %                     int_monthly_index_D = int_monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % LEU Monthly Drug
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    x0;
                    x0(1) = x0(1) + LEU_inj_data(LEU_indicator); %u2
                    
                    LEU_indicator = LEU_indicator + 1;
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                
                
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel(t,x,params),timespan_D,x0);
                %[Trundr,Yrundr]
                
                %PUT IN CHECKING LOOP FOR T TO SEE IF A NUMBER IS
                %REPEATEAD BEFORE ADDING
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                end
                
                x0=[Yrun(end,1)];
                
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             int_monthly_index_D = 1;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        elseif u == 1
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     monthly_index_D = monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    LEU_indicator = LEU_indicator + 1;
                end
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel(t,x,params),timespan_D,x0);
                %[Trundr,Yrundr]
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                    
                end
                x0=[Yrun(end,1)];
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            
        end
    end
    y_D = [y_D; Yrun(end,:)]; % #ok<AGROW>
    t_D = [t_D; Trun(end,:)];
    
    
    
    % disp('switch 1 is')
    switchequationtime{1};
    % disp('switch 2 is')
    switchequationtime{2};
    % disp('switch 3 is')
    switchequationtime{3};
    % disp('switch 4 is')
    switchequationtime{4};
    % disp('switch 5 is')
    switchequationtime{5};
    % disp('switch 6 is')
    switchequationtime{6};
    % disp('switch 7 is')
    switchequationtime{7};
    % disp('switch 8 is')
    switchequationtime{8};
    % disp('switch 9 is')
    switchequationtime{9};
    % disp('switch 10 is')
    switchequationtime{10};
    % disp('switch 11 is')
    switchequationtime{11};
    % disp('switch 12 is')
    switchequationtime{12};
    % disp('switch 13 is')
    switchequationtime{13};
    % disp('switch 14 is')
    switchequationtime{14};
    % disp('switch 15 is')
    switchequationtime{15};
    % disp('switch 16 is')
    switchequationtime{16};
    % disp('switch 17 is')
    switchequationtime{17};
    % disp('switch 18 is')
    switchequationtime{18};
    % disp('switch 19 is')
    switchequationtime{19};
end
timesthishasrun=timesthishasrun+1;
%disp('how many times has this run')
timesthishasrun;


%%% This second set of ode's is actually solving for Androgen
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for k = 1:n
    tspan = tdata(change(k)):1:(tdata(change(k+1))-1);
    u = 1 - mod(k,2);
    params(11) = u;
    if u == 0
        %if k == 1
        %x0(2) = x0(2) + 100;
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             if int_monthly_index <= 2
            %
            %                 a0(2) = a0(2) + 200;
            %
            %             else
            %                 % u1
            %                 a0(2) = a0(2) + 100;
            %             end
            %
            %             %x0
            %             % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 %u2
            %                 a0(3) = a0(3) + 7.5;
            %                 monthly_index = monthly_index + 1;
            %                 int_monthly_index = int_monthly_index + 1;
            %             end
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % CPA Daily Drug
            change_daily_intake(mm);
            
            if CPA_inj_data(CPA_indicator) ~= 0                         % If-statement to avoid numerical error
                    a0(2) = a0(2) + CPA_inj_data(CPA_indicator);
            end
            
            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)

                CPA_indicator = CPA_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % LEU Monthly Drug
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                if LEU_inj_data(LEU_indicator) ~= 0
                    a0(3) = a0(3) + LEU_inj_data(LEU_indicator);
                end
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            
            
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop(t,a,params),timespan,a0);
            %[Trun,Yrun]
            a0 = [Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)]; %#ok<AGROW>
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];   %#ok<AGROW>
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        int_monthly_index = 1;
    elseif u == 1
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 monthly_index = monthly_index + 1;
            %             end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)
                
                CPA_indicator = CPA_indicator + 1;
                
            end
            
            
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop(t,a,params),timespan,a0);
            %[Trun,Yrun]
            a0 = [Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)]; %#ok<AGROW>
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];   %#ok<AGROW>
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        
    end
end
y = [y; Yrun(end,:)];
t = [t; Trun(end,:)];
end


%% Drug Level of u2 (used to find values for which f2 equation will switch)
function dx = druglevel(t,x,params)
%%%%%%%%%%%%%%%% drug model parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta2 = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDelta2*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end


%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop(t,a,params)
global switchequationtime startedonLEU tf2 tf3 change_androgen
dDelta = params(1); %0.0495;%p(19); 0.0495;
dDelta1 = params(2); %0.5;%p(20);
dDelta2 = params(3); %0.06;%p(21);
dBeta1 = params(4); %0.5;%p(22);
%dBeta2 = 0.05;%params(5); %0.05;%p(23);
%dBeta3 = 0.1;%params(6); %0.1;%p(24);
%dAlpha1 = params(7); %1;%p(26); % 1
a1f=params(5);
a2f=params(6);
a3f=params(7);
a4f=params(12);
gamma1 = params(8); %0.9
gamma2 = params(9); %0.045;
A0 = params(10);

%separates solutions
A = a(1); u1 = a(2); u2 = a(3);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
f1 = 1/(1 + (u1/dBeta1));

%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points
if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(a4f*t+1)).^(-t.*a1f))-((1/(1+exp(30*t))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{1})))));
        tf2=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(a4f*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*a1f))-((1/(1+exp(30*(t-switchequationtime{2})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{3})))));
        tf2=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(a4f*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*a1f))-((1/(1+exp(30*(t-switchequationtime{4})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{5})))));
        tf2=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(a4f*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*a1f))-((1/(1+exp(30*(t-switchequationtime{6})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{7})))));
        tf2=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(a4f*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*a1f))-((1/(1+exp(30*(t-switchequationtime{8})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{9})))));
        tf2=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(a4f*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*a1f)-((1/(1+exp(30*(t-switchequationtime{10})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{11})))));
        tf2=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(a4f*(t-switchequationtime{12})+tf2)).^(-(t-switchequationtime{12}).*a1f)-((1/(1+exp(30*(t-switchequationtime{12})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{13})))));
        tf2=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(a4f*(t-switchequationtime{14})+tf2)).^(-(t-switchequationtime{14}).*a1f)-((1/(1+exp(30*(t-switchequationtime{14})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{15})))));
        tf2=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(a4f*(t-switchequationtime{16})+tf2)).^(-(t-switchequationtime{16}).*a1f)-((1/(1+exp(30*(t-switchequationtime{16})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{17})))));
        tf2=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(a4f*(t-switchequationtime{18})+tf2)).^(-(t-switchequationtime{18}).*a1f)-((1/(1+exp(30*(t-switchequationtime{18})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{19})))));
        tf2=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(a4f*(t-switchequationtime{20})+tf2)).^(-(t-switchequationtime{20}).*a1f)-((1/(1+exp(30*(t-switchequationtime{20})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{21})))));
        tf2=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(a4f*(t-switchequationtime{22})+tf2)).^(-(t-switchequationtime{22}).*a1f)-((1/(1+exp(30*(t-switchequationtime{22})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{23}&& t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{23})))));
        tf2=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(a4f*(t-switchequationtime{24})+tf2)).^(-(t-switchequationtime{24}).*a1f)-((1/(1+exp(30*(t-switchequationtime{24})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{25}&& t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{25})))));
        tf2=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(a4f*(t-switchequationtime{26})+tf2)).^(-(t-switchequationtime{26}).*a1f)-((1/(1+exp(30*(t-switchequationtime{26})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{27}&& t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{27})))));
        tf2=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(a4f*(t-switchequationtime{28})+tf2)).^(-(t-switchequationtime{28}).*a1f)-((1/(1+exp(30*(t-switchequationtime{28})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{29}&& t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{29})))));
        tf2=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(a4f*(t-switchequationtime{30})+tf2)).^(-(t-switchequationtime{30}).*a1f)-((1/(1+exp(30*(t-switchequationtime{30})))).*((1-tf2)/.5));
        tf3=f2;
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t)))));
        tf2=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(a4f*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*a1f))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        tf2=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(a4f*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*a1f))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        tf2=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(a4f*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*a1f))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        tf2=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(a4f*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*a1f))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        tf2=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(a4f*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*a1f))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        tf2=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(a4f*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*a1f))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        tf2=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(a4f*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*a1f))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        tf2=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(a4f*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*a1f))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        tf2=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(a4f*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*a1f))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        tf2=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(a4f*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*a1f))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        tf2=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(a4f*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*a1f))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        tf2=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(a4f*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*a1f))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        tf2=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(a4f*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*a1f))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        tf2=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(a4f*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*a1f))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        tf2=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(a4f*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*a1f))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        tf2=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(a4f*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*a1f))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        tf2=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(a4f*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*a1f))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        tf2=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(a4f*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*a1f))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-tf2)/.5));
        tf3=f2;
    end
end

F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if change_androgen == 0
    dA = gamma2 + gamma1*(A0 - A) - gamma1*A0*(1-F);
elseif change_androgen == 1
    dA = gamma2 + gamma1*(1 - A/A0)*F - dDelta*A;
elseif change_androgen == 2
    dA = gamma2 + gamma1*(A0 - A)*F - dDelta*A;
end
du1 = - dDelta1*u1;
du2 = - dDelta2*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
da = [dA; du1; du2];

end

%% Find indeces
function [t_data_indices, t_indices] = indices_finder(t_data,t)
[~,t_indices] = intersect(t,t_data,'stable');
[~,t_data_indices] = intersect(t_data,t(t_indices),'stable');
end



























































%% Now fit PSA












































function [out] =  Fitting_PSA_model_1
global Full_model_params ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 timesthishasrun tf3 error_method weight change_androgen LIST

%{
    This file uses model 1 and fits based off of drug level, takes the patients
    numbers from variable LIST and performs parameter
    estimation using fmincon. Parameters are stored for each patient in p#.mat, and for
    every patient in par_all.mat.
 
    Parameter estimation can be done for one_pop,two_pop,portz,and hirata models.
 
   Created by Javier Baez 2016
    Modified by Trevor Reckell, Kyle Nguyen, and Tin Phan 2019
%}
%{
    %%%%%%%%%%%%%%%% FEATURES %%%%%%%%%%%%%%%%
    Optimset: options ~ Line 38
    Number of fitting cycles: n ~ Line 43
    Model name: yy, ~ Line 34
    List of patients: List, Line ~70-89
    Lower Bounds/Upper Bounds: LB/UB, Line ~150-160
    Initial Parameters: IC, Line ~173
    Show Error Matrix: all_fitting_errors, Line ~315
    Fitting PSA/Androgen Error: Line ~362-372
%}
options = optimset('Algorithm','interior-point','TolX',1e-14,'TolFun',1e-14,'TolCon'...
    ,1e-14,'MaxIter',3000,'MaxFunEvals',4000);
% options = optimset('Algorithm','interior-point','TolX',1e-2,'TolFun',1e-2,'TolCon'...
%     ,1e-2,'MaxIter',20,'MaxFunEvals',20);
n = 3;              % Number of fitting cycles
model = 'full_androgen_model';
nParams = 30;
%%%%%%%%%%%%%%%%%%%%%%%% Initialization of arrays and variables %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%LIST = 93;
%       LIST = [6, 12, 14, 15, 19, 28, 29, 36, 37, 39, 40, 54, 55, 58, 60, 64, 66, 77, 78, 79];

totalPatients = length(LIST);              % total number of patients
patients = cell(1,totalPatients);                          % creates a cell array to hold patient data
counter = 1;                               % counter for patients and change array
ind = cell(1,totalPatients);               % initializes the index for the S structure
change = ones(1,n+1);                      % vector stores times when treatment changed
par_store = zeros(nParams,totalPatients);  % used to store parameter values for each fit

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
drugs = cell(1,totalPatients);
cur_dir = pwd;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%% Creates Structure to store all patient data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ii = LIST
    patient = strcat('patient',num2str(ii));   % Patient with corresp number
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patient,'.txt');  % Complete name of file patient#.txt
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  %  file = strcat(cur_dir,'/Data_62/',patient,'.txt');  % Complete name of file patient#.txt
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    var = load(file);                          % holds variable just loaded
    patients(counter) = {var};                 % stores patient data into cell patients
    x = strcat('a',num2str(counter));          % Creates index for structure S
    ind{counter} = x;                          % puts all indexed in ind cell array
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    patientd = strcat('patientd',num2str(ii));
    drug_file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patientd,'.txt');
   % drug_file = strcat(cur_dir,'/Drug_Data/',patient,'.txt');
    drug_data = load(drug_file);
    drugs(counter) = {drug_data};
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    counter = counter+ 1;                      % increases counter
end
S = cell2struct(patients,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
S_drug = cell2struct(drugs,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
all_fitting_errors = [];
%%%%%%%%%%%%%%%%%%%%%%%%%%% Runs the fitting for the selected patients %%%%%%%%%%%%%%%%%%%%%
for i =1:totalPatients
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    %     Tdrug=[];
    %     criticaldruglevel=0.0055;
    %     tdrugcntr=1;
    %     Ydrug=[];
    %     indeces=1;
    %     for h=1:30
    %         switchequationtime{h} = 10000;
    %     end
    %     timesthishasrun=0;
    %     startedonLEU=1;
    %     tf2=1;  %t_a in paper
    %     tf3=0;  %t_b in paper
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    fprintf('Started fitting for patient %d\n',LIST(i))
    name = ['p',num2str(LIST(i))];    % where parameters will be saved
    index = char(ind(i));             % Index to calll specific patients
    patient = S.(index);              % calls specific patient from list S
    t = patient(:,2)+1;               % time vector in days
    psa = patient(:,3);               % psa vector of values
    androgen= patient(:,4);           % androgen vector of value
    cycle_treatment = patient(:,5);
    treatment = patient(:,6);         % treatment vector of values
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CPA daily
    % LEU monthly
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    drug_data = S_drug.(index);
    t_CPA_data = drug_data(:,2)+1;
    t_LEU_data = drug_data(:,2)+1;
    CPA_inj_data = drug_data(:,3);
    LEU_inj_data = drug_data(:,4);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    %%%%%%%%%%%%%%%% Finds periods of on and off treatment %%%%%%%%%%%%%%%%%%%%
    jj = 0;
    for a = 1:length(treatment)
        if a==1
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) - treatment(a-1) ~= 0
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) ~= mod(jj,2) % When treatment change occurs
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        end
    end
    change(jj+1) = length(treatment);     % Last day of treatment
    monthly_injection = t;
    
    %% Finds length and corresponding time for each treatment cycle
    %%%%%%%%%%%%%%%%%%%%%% Bounds For Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a = max(androgen);
    b = min(androgen(change(1):change(4)));
    
    % dDelta                        % dDelta1 deltaC                % dDelta2deltaL
    LB(1) = ANDROGEN_params(1);    LB(2) = ANDROGEN_params(2);       LB(3) = ANDROGEN_params(3);
    UB(1) = ANDROGEN_params(1);    UB(2) = ANDROGEN_params(2);       UB(3) = ANDROGEN_params(3);
    % Beta1                          % a1f                          % a2f
    LB(4) = ANDROGEN_params(4);    LB(5) = ANDROGEN_params(5);       LB(6) = ANDROGEN_params(6);
    UB(4) = ANDROGEN_params(4);    UB(5) = ANDROGEN_params(5);       UB(6) = ANDROGEN_params(6);
    % a3f                           % gamma1                             % gamma2
    LB(7) = ANDROGEN_params(7);    LB(8) = ANDROGEN_params(8);       LB(9) = ANDROGEN_params(9);
    UB(7) = ANDROGEN_params(7);    UB(8) = ANDROGEN_params(8);       UB(9) = ANDROGEN_params(9);
    % A0                               %a4f
    LB(10) = ANDROGEN_params(10);    LB(30)= ANDROGEN_params(12);
    UB(10) = ANDROGEN_params(10);    UB(30)= ANDROGEN_params(12);
   %{ 
    % mu1             % mu2               % q1              % q2
    LB(11) = 0.001;   LB(12) = 0.001;     LB(13) = b+.2;    LB(14) = 0.01;
    UB(11) = 0.09;    UB(12) = 0.09;      UB(13) = b+.5;    UB(14) = b +.2;
    % b               % sigma             % epsilon
    LB(15) = 0.0001;  LB(16) = 0.001;     LB(17) = 0.0001;
    UB(15) = 0.1;     UB(16) = 1;         UB(17) = 0.1;
    % d1              % d2                % dd1             % dd2
    LB(18) = 0.001;   LB(19) = 0.001;     LB(20) = 1;       LB(21) = 1;
    UB(18) = 0.09;    UB(19) = 0.01;      UB(20) = 90;      UB(21) = 90;
    % R1              % R2                % c               % K
    LB(22) = 0;       LB(23) = 1;         LB(24) = 0.00001; LB(25) = 0.8;
    UB(22) = 3;       UB(23) = 6;         UB(24) = 0.0001;  UB(25) = 1.7;
    % m
    LB(26) = 0.01;
    UB(26) = 0.9;
    % X10             % X20
    LB(27) = 0.009;   LB(28) = 0.00001;
    UB(27) = 0.02;    UB(28) = 0.001;
    % u
    LB(29)  = 0;
    UB(29)  = 0;
    %}
 
    LB(11)=0.080594092386138;
    UB(11)=LB(11);
    LB(12)=0.089999953200660;
    UB(12)=LB(12);
    LB(13)=0.443546790636327;
    UB(13)=LB(13);
    LB(14)=0.010000154771439;
    UB(14)=LB(14);
    LB(15)=0.001804005269463;
    UB(15)=LB(15);
    LB(16)=0.999999632925593;
    UB(16)=LB(16);
    LB(17)=0.056095312085952;
    UB(17)=LB(17);
    LB(18)=0.089999487666700;
    UB(18)=LB(18);
    LB(19)=0.001000042320931;
    UB(19)=LB(19);
    LB(20)=1.000000349084289;
    UB(20)=LB(20);
    LB(21)=3.060231546513526;
    UB(21)=LB(21);
    LB(22)=0.487233086906786;
    UB(22)=LB(22);
    LB(23)=5.996068402070578;
    UB(23)=LB(23);
    LB(24)=0.000099961067515;
    UB(24)=LB(24);
    LB(25)=1.653697805149978;
    UB(25)=LB(25);
    LB(26)=0.899997969874721;
    UB(26)=LB(26);
    LB(27)=0.014667474206152;
    UB(27)=LB(27);
    LB(28)=0.000505080435354;
    UB(28)=LB(28);
    LB(29)=0;
    UB(29)=0;
    %}
    
    x0 = 0; %collects init cond in a column vector (u1,u2)
    a0 = [androgen(1); 0; 0; 0.01; 0.0001; psa(1); 0.9*androgen(1) ]; %(A, u1, u2, x1, x2, P, Q)
    
    %%%%%%%%%%%%%%%%%%%%%% Optimization Step %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    IC = LB; % initial parameter values
    [params,~] = fmincon(@(params)objective2(params,psa,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)...
        ,IC,[],[],[],[],LB,UB,[],options); % Finds optimized parameters
    %     [params,~] = fmincon(@(params)objective2(params,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)...
    %        ,IC,[],[],[],[],LB,UB,[],options); % Finds optimized parameters
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a1ff=params(5);
    a2ff=params(6);
    a3ff=params(7);
    a4ff=params(30);
    
    tint = t(1:change(n+1));
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [T1_test,Y1_test] = run_model2(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    %     [T1_test,Y1_test] = run_model2(params,tint,change,x0,a0,n,model,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    result = [T1_test,Y1_test];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%% End Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Save Parameter Values %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    par_store(:,i) = params; % stores parameters in a matrix to be used later for predictions and errors
    Full_model_params=params
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Calculate Average Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    fitting_error = objective2(params,psa,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    %     fitting_error = objective2(params,and_data,tdata,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    all_fitting_errors = [all_fitting_errors; LIST(i) fitting_error];
    fprintf('Finished fitting for patient %d\n',LIST(i))
end
par_store = par_store';
average_fitting_error = sum(all_fitting_errors(:,2))/length(all_fitting_errors(:,2));
all_fitting_errors = [all_fitting_errors; -1 average_fitting_error];
fprintf('Average PSA fitting error: %d \n',average_fitting_error);
end

%%
%%%%%%%%%%%%%%%%%  Minimizes the Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [err]= objective2(params,psa_data,and_data,tdata,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
%{
     This function serves as the objective function that fmincon uses to find
     optimal parameter values.
     params  =  vector of parameters to fit
     psadata =  psa data
     change  =  vecotor that with the time steps at which treatmet is switched
     tdata   =  time data
     n       =  the number of periods of treatment to fit
%}
and_data = and_data(change(1):change(n+1));
psa_data = psa_data(change(1):change(n+1));
% x0 = 0;
% a0 = [and_data(1); 0; 0;];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[T1run,Y1run] = run_model2(params,tdata,change,x0,a0,n,model,psa_data,and_data,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
% [T1run,Y1run] = run_model2(params,tdata,change,x0,a0,n,model,and_data,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% MSE %%%%%%%%%%%%%%%%%%%%%%%%%%%
tint = tdata(change(1):change(n+1));

[t_data_indices, t_indices] = indices_finder2(tint,T1run);

AND = Y1run(t_indices,1);
PSA = Y1run(t_indices,6);
and_data = and_data(t_data_indices);
psa_data = psa_data(t_data_indices);
erra = sum((AND-and_data).^2)/length(AND); %real(AND)
errp = sum((PSA-psa_data).^2)/length(PSA);

err = erra + errp;             %             err = errp + erra;
end

%%%%%%%%%%%%%%%%  Runs the Model and Generates synthetic data %%%%%%%%%%%%
function [t,y] = run_model2(params,tdata,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)

global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 tf3 timesthishasrun
Tdrug=[];
criticaldruglevel=0.0055;
tdrugcntr=1;
Ydrug=[];
indeces=1;
for h=1:58
    switchequationtime{h} = 10000;
end
timesthishasrun=0;
startedonLEU=1;
tf2=1;  %t_a in paper
tf3=1;  %t_b in paper
%a0(4) = params(27);
%a0(5) = params(28);
%x0(4) = params(27);
%x0(5) = params(28);
y = [];                                     % Initial vector for solution
t = [];
y_D=[];
t_D=[];
%tint = tdata(change(n+1));                   % Time interval to run solution
monthly_index = 1;
int_monthly_index = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake = 1:1:tdata(change(n+1));
change_monthly_intake = monthly_injection(change(1):change(n+1));
monthly_injection_D=monthly_injection;
change_D=change;
tdata_D=tdata;
monthly_index_D = 1;
int_monthly_index_D = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake_D = 1:1:tdata_D(change_D(n+1));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% change_monthly_intake_D = monthly_injection_D(change_D(1):change_D(n+1));
% monthly_injection_D=monthly_injection;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% This first set ode and conditional statements is simply to find
%%% where the f2 should switch from one equation to the other based on
%%% the critical drug level

if timesthishasrun<50
    for k = 1:n
        tspan_D = tdata_D(change_D(k)):1:(tdata_D(change_D(k+1))-1);
        u = 1 - mod(k,2);
        params(29) = u;
        if u == 0
            %if k == 1
            %x0(2) = x0(2) + 100;
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     x0(1) = x0(1) + 7.5; %u2
                %
                %                     monthly_index_D = monthly_index_D + 1;
                %                     int_monthly_index_D = int_monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % LEU Monthly Drug
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    x0;
                    x0(1) = x0(1) + LEU_inj_data(LEU_indicator); %u2
                    
                    LEU_indicator = LEU_indicator + 1;
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel2(t,x,params),timespan_D,x0);
                %[Trundr,Yrundr]
                
                %PUT IN CHECKING LOOP FOR T TO SEE IF A NUMBER IS
                %REPEATEAD BEFORE ADDING
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)<=1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                end
                
                x0=[Yrun(end,1)];
                
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             int_monthly_index_D = 1;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        elseif u == 1
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     monthly_index_D = monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    LEU_indicator = LEU_indicator + 1;
                end
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                
                
                
                %NEED TO ADD SAME SECTION AS ABOVE HERE
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel2(t,x,params),timespan_D,x0);
                %[Trundr,Yrundr]
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                    
                end
                x0=[Yrun(end,1)];
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            
        end
    end
    y_D = [y_D; Yrun(end,:)];
    t_D = [t_D; Trun(end,:)];
    
    
    
    % disp('switch 1 is')
    switchequationtime{1};
    % disp('switch 2 is')
    switchequationtime{2};
    % disp('switch 3 is')
    switchequationtime{3};
    % disp('switch 4 is')
    switchequationtime{4};
    % disp('switch 5 is')
    switchequationtime{5};
    % disp('switch 6 is')
    switchequationtime{6};
    % disp('switch 7 is')
    switchequationtime{7};
    % disp('switch 8 is')
    switchequationtime{8};
    % disp('switch 9 is')
    switchequationtime{9};
    % disp('switch 10 is')
    switchequationtime{10};
    % disp('switch 11 is')
    switchequationtime{11};
    % disp('switch 12 is')
    switchequationtime{12};
    % disp('switch 13 is')
    switchequationtime{13};
    % disp('switch 14 is')
    switchequationtime{14};
    % disp('switch 15 is')
    switchequationtime{15};
    % disp('switch 16 is')
    switchequationtime{16};
    % disp('switch 17 is')
    switchequationtime{17};
    % disp('switch 18 is')
    switchequationtime{18};
    % disp('switch 19 is')
    switchequationtime{19};
end
timesthishasrun=timesthishasrun+1;
%disp('how many times has this run')
timesthishasrun;


%%% This second set of ode's is actually solving for Androgen
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for k = 1:n
    tspan = tdata(change(k)):1:(tdata(change(k+1))-1);
    u = 1 - mod(k,2);
    params(29) = u;
    if u == 0
        %if k == 1
        %x0(2) = x0(2) + 100;
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             if int_monthly_index <= 2
            %
            %                 a0(2) = a0(2) + 200;
            %
            %             else
            %                 % u1
            %                 a0(2) = a0(2) + 100;
            %             end
            %
            %             %x0
            %             % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 %u2
            %                 a0(3) = a0(3) + 7.5;
            %                 monthly_index = monthly_index + 1;
            %                 int_monthly_index = int_monthly_index + 1;
            %             end
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % CPA Daily Drug
                
            if CPA_inj_data(CPA_indicator) ~= 0                         % If-statement to avoid numerical error
                    a0(2) = a0(2) + CPA_inj_data(CPA_indicator);
            end

            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)

                CPA_indicator = CPA_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % LEU Monthly Drug
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                if LEU_inj_data(LEU_indicator) ~= 0
                    a0(3) = a0(3) + LEU_inj_data(LEU_indicator);
                end
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop2(t,a,params),timespan,a0);
            %[Trun,Yrun]
            a0 = Yrun(end,:); %[Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)]; %#ok<AGROW>
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];   %#ok<AGROW>
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %         int_monthly_index = 1;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif u == 1
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 monthly_index = monthly_index + 1;
            %             end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)
                
                CPA_indicator = CPA_indicator + 1;
                
            end
            
            
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop2(t,a,params),timespan,a0);
            %[Trun,Yrun]
            a0 = Yrun(end,:); %[Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)];
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        
    end
end
y = [y; Yrun(end,:)];
t = [t; Trun(end,:)];
end

%% Drug Level of u2 (used to find values for which f2 equation will switch)
function dx = druglevel2(t,x,params)
%%%%%%%%%%%%%%%% drug model parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta2 = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDelta2*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end

%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop2(t,a,params)
global switchequationtime startedonLEU tf2 tf3
%%%%%%%%%%%%%%%%%%%% Drug Model Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta = params(1);
dDelta1 = params(2);
dDelta2 = params(3);
dBeta1 = params(4);
a1f=params(5);
a2f=params(6);
a3f=params(7);
a4f=params(30);
gamma1 = params(8);
gamma2 = params(9);
A0 = params(10);

%%%%%%%%%%%%%%%%%%%% Tin Impact Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mu1 = params(11);   mu2 = params(12);
q1 = params(13);    q2 = params(14);
b = params(15);     sigma = params(16);
epsilon = params(17);
d1 = params(18);    d2 = params(19);
dd1 = params(20);   dd2 = params(21);
R1 = params(22);    R2 = params(23);
c = params(24);     K = params(25);
m = params(26);

u = params(29);


%separates solutions
A = a(1); u1 = a(2); u2 = a(3); x1 = a(4); x2 = a(5); P = a(6); Q = a(7);
%%%%%%%%%%%%%%%%%%%  Shortcuts %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Drug Model
% Drug 1 Effectiveness
f1 = 1/(1 + (u1/dBeta1));
%%%%%% Tin Impact model
% Droop Equation Growth Rate
if q1>Q
    ux1 = 0;
else
    ux1 = mu1*(1 - abs(q1)/Q);
end
if q2 > Q
    ux2 = 0;
else
    ux2 = mu2*(1 - abs(q2)/Q);
end
% Death rate dues to intracellular androgen
Dx1 = d1*R1/(Q+R1);    Dx2 = d2*R2/(Q+R2);
% Cell transformation
lambda = c*K/(Q + K);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points
if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(a4f*t+1)).^(-t.*a1f))-((1/(1+exp(30*t))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{1})))));
        tf2=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(a4f*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*a1f))-((1/(1+exp(30*(t-switchequationtime{2})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{3})))));
        tf2=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(a4f*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*a1f))-((1/(1+exp(30*(t-switchequationtime{4})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{5})))));
        tf2=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(a4f*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*a1f))-((1/(1+exp(30*(t-switchequationtime{6})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{7})))));
        tf2=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(a4f*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*a1f))-((1/(1+exp(30*(t-switchequationtime{8})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{9})))));
        tf2=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(a4f*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*a1f)-((1/(1+exp(30*(t-switchequationtime{10})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{11})))));
        tf2=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(a4f*(t-switchequationtime{12})+tf2)).^(-(t-switchequationtime{12}).*a1f)-((1/(1+exp(30*(t-switchequationtime{12})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{13})))));
        tf2=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(a4f*(t-switchequationtime{14})+tf2)).^(-(t-switchequationtime{14}).*a1f)-((1/(1+exp(30*(t-switchequationtime{14})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{15})))));
        tf2=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(a4f*(t-switchequationtime{16})+tf2)).^(-(t-switchequationtime{16}).*a1f)-((1/(1+exp(30*(t-switchequationtime{16})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{17})))));
        tf2=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(a4f*(t-switchequationtime{18})+tf2)).^(-(t-switchequationtime{18}).*a1f)-((1/(1+exp(30*(t-switchequationtime{18})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{19})))));
        tf2=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(a4f*(t-switchequationtime{20})+tf2)).^(-(t-switchequationtime{20}).*a1f)-((1/(1+exp(30*(t-switchequationtime{20})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{21})))));
        tf2=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(a4f*(t-switchequationtime{22})+tf2)).^(-(t-switchequationtime{22}).*a1f)-((1/(1+exp(30*(t-switchequationtime{22})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{23})))));
        tf2=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(a4f*(t-switchequationtime{24})+tf2)).^(-(t-switchequationtime{24}).*a1f)-((1/(1+exp(30*(t-switchequationtime{24})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{25})))));
        tf2=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(a4f*(t-switchequationtime{26})+tf2)).^(-(t-switchequationtime{26}).*a1f)-((1/(1+exp(30*(t-switchequationtime{26})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{27})))));
        tf2=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(a4f*(t-switchequationtime{28})+tf2)).^(-(t-switchequationtime{28}).*a1f)-((1/(1+exp(30*(t-switchequationtime{28})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{29})))));
        tf2=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(a4f*(t-switchequationtime{30})+tf2)).^(-(t-switchequationtime{30}).*a1f)-((1/(1+exp(30*(t-switchequationtime{30})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{31}&& t<=switchequationtime{32}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{31}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{31})))));
        tf2=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(log(a4f*(t-switchequationtime{32})+tf2)).^(-(t-switchequationtime{32}).*a1f)-((1/(1+exp(30*(t-switchequationtime{32})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{33}&& t<=switchequationtime{34}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{33}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{33})))));
        tf2=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(log(a4f*(t-switchequationtime{34})+tf2)).^(-(t-switchequationtime{34}).*a1f)-((1/(1+exp(30*(t-switchequationtime{34})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{35}&& t<=switchequationtime{36}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{35}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{35})))));
        tf2=f2;
    elseif t>switchequationtime{36} && t<=switchequationtime{37}
        f2=(log(a4f*(t-switchequationtime{36})+tf2)).^(-(t-switchequationtime{36}).*a1f)-((1/(1+exp(30*(t-switchequationtime{36})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{37}&& t<=switchequationtime{38}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{37}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{37})))));
        tf2=f2;
    elseif t>switchequationtime{38} && t<=switchequationtime{39}
        f2=(log(a4f*(t-switchequationtime{38})+tf2)).^(-(t-switchequationtime{38}).*a1f)-((1/(1+exp(30*(t-switchequationtime{38})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{39}&& t<=switchequationtime{40}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{39}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{39})))));
        tf2=f2;
    elseif t>switchequationtime{40} && t<=switchequationtime{41}
        f2=(log(a4f*(t-switchequationtime{40})+tf2)).^(-(t-switchequationtime{40}).*a1f)-((1/(1+exp(30*(t-switchequationtime{40})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{41}&& t<=switchequationtime{42}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{41}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{41})))));
        tf2=f2;
    elseif t>switchequationtime{42} && t<=switchequationtime{43}
        f2=(log(a4f*(t-switchequationtime{42})+tf2)).^(-(t-switchequationtime{42}).*a1f)-((1/(1+exp(30*(t-switchequationtime{42})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{43}&& t<=switchequationtime{44}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{43}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{43})))));
        tf2=f2;
    elseif t>switchequationtime{44} && t<=switchequationtime{45}
        f2=(log(a4f*(t-switchequationtime{44})+tf2)).^(-(t-switchequationtime{44}).*a1f)-((1/(1+exp(30*(t-switchequationtime{44})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{45}&& t<=switchequationtime{46}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{45}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{45})))));
        tf2=f2;
    elseif t>switchequationtime{46} && t<=switchequationtime{47}
        f2=(log(a4f*(t-switchequationtime{46})+tf2)).^(-(t-switchequationtime{46}).*a1f)-((1/(1+exp(30*(t-switchequationtime{46})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{47}&& t<=switchequationtime{48}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{47}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{47})))));
        tf2=f2;
    elseif t>switchequationtime{48} && t<=switchequationtime{49}
        f2=(log(a4f*(t-switchequationtime{48})+tf2)).^(-(t-switchequationtime{48}).*a1f)-((1/(1+exp(30*(t-switchequationtime{48})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{49}&& t<=switchequationtime{50}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{49}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{49})))));
        tf2=f2;
    elseif t>switchequationtime{50} && t<=switchequationtime{51}
        f2=(log(a4f*(t-switchequationtime{50})+tf2)).^(-(t-switchequationtime{50}).*a1f)-((1/(1+exp(30*(t-switchequationtime{50})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{51}&& t<=switchequationtime{52}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{51}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{51})))));
        tf2=f2;
    elseif t>switchequationtime{52} && t<=switchequationtime{53}
        f2=(log(a4f*(t-switchequationtime{52})+tf2)).^(-(t-switchequationtime{52}).*a1f)-((1/(1+exp(30*(t-switchequationtime{52})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{53}&& t<=switchequationtime{54}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{53}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{53})))));
        tf2=f2;
    elseif t>switchequationtime{54} && t<=switchequationtime{55}
        f2=(log(a4f*(t-switchequationtime{54})+tf2)).^(-(t-switchequationtime{54}).*a1f)-((1/(1+exp(30*(t-switchequationtime{54})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{55}&& t<=switchequationtime{56}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{55}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{55})))));
        tf2=f2;
    elseif t>switchequationtime{56} && t<=switchequationtime{57}
        f2=(log(a4f*(t-switchequationtime{56})+tf2)).^(-(t-switchequationtime{56}).*a1f)-((1/(1+exp(30*(t-switchequationtime{56})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{57}&& floor(t)<=switchequationtime{58}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{57}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{57})))));
        tf2=f2;
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t)))));
        tf2=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(a4f*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*a1f))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        tf2=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(a4f*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*a1f))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        tf2=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(a4f*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*a1f))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        tf2=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(a4f*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*a1f))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        tf2=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(a4f*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*a1f))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        tf2=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(a4f*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*a1f))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        tf2=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(a4f*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*a1f))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        tf2=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(a4f*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*a1f))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        tf2=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(a4f*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*a1f))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        tf2=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(a4f*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*a1f))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        tf2=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(a4f*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*a1f))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        tf2=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(a4f*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*a1f))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        tf2=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(a4f*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*a1f))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        tf2=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(a4f*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*a1f))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        tf2=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(a4f*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*a1f))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        tf2=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(a4f*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*a1f))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        tf2=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(a4f*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*a1f))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        tf2=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(a4f*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*a1f))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-tf2)/.5));
        tf3=f2;
    end
end

F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dA = gamma2 + gamma1*(1 - A/A0)*F - dDelta*A;
du1 = - dDelta1*u1;
du2 = - dDelta2*u2;
dx1 = ux1*x1 - Dx1*x1 - dd1*x1*x1 - lambda*x1;
dx2 = ux2*x2 - Dx2*x2 - dd2*x2*x2 + lambda*x2;
dP  = b*Q + sigma*Q*(x1 + x2) - epsilon*P;
dQ  = m*(A-Q) - (ux1*Q*x1 + ux2*Q*x2)/(x1+x2);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
da = [dA; du1; du2; dx1; dx2; dP; dQ];

end

%% Find indeces
function [t_data_indices, t_indices] = indices_finder2(t_data,t)
[~,t_indices] = intersect(t,t_data,'stable');
[~,t_data_indices] = intersect(t_data,t,'stable');
% [~,t_data_indices] = intersect(t_data,t(t_indices),'stable');
end










































































































%% Forecasting












































































function [out] =  forecasting_model_1
global Full_model_params ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 timesthishasrun tf3 error_method weight change_androgen Whenfittingstopped LIST
%{
    This file uses model 1 and fits based off of drug level, takes the patients
    numbers from variable LIST and performs parameter
    estimation using fmincon. Parameters are stored for each patient in p#.mat, and for
    every patient in par_all.mat.

    Parameter estimation can be done for one_pop,two_pop,portz,and hirata models.

   Created by Javier Baez 2016
    Modified by Trevor Reckell, Kyle Nguyen, and Tin Phan 2019
%}
%{
    %%%%%%%%%%%%%%%% FEATURES %%%%%%%%%%%%%%%%
    Optimset: options ~ Line 38
    Number of fitting cycles: n ~ Line 43
    Model name: yy, ~ Line 34
    List of patients: List, Line ~70-89
    Lower Bounds/Upper Bounds: LB/UB, Line ~150-160
    Initial Parameters: IC, Line ~173
    Show Error Matrix: all_fitting_errors, Line ~315
    Fitting PSA/Androgen Error: Line ~362-372
%}
options = odeset('RelTol',1e-12,'AbsTol',1e-14);
n = 5;              % Number of fitting cycles
model = 'full_androgen_model';
nParams = 30;
%%%%%%%%%%%%%%%%%%%%%%%% Initialization of arrays and variables %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         LIST = [1,6,12,14,15,16,17,19,24,25,28,29,31,32,36,37,39,40,42,44,51,52,54,55,58,60,61,62,63,...
%            64,66,75,77,78,79,83,84,85,87,88,91,93,94,95,96,97,99,100,101,102,104,105,106,107,108,109];
%       LIST = [6, 12, 14, 15, 19, 28, 29, 36, 37, 39, 40, 54, 55, 58, 60, 64, 66, 77, 78, 79];
%     LIST=

totalPatients = length(LIST);              % total number of patients
patients = cell(1,totalPatients);                          % creates a cell array to hold patient data
counter = 1;                               % counter for patients and change array
ind = cell(1,totalPatients);               % initializes the index for the S structure
change = ones(1,n+1);                      % vector stores times when treatment changed
par_store = zeros(nParams,totalPatients);  % used to store parameter values for each fit

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
drugs = cell(1,totalPatients);
cur_dir = pwd;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% Creates Structure to store all patient data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ii = LIST
    patient = strcat('patient',num2str(ii));   % Patient with corresp number
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patient,'.txt'); 
%    file = strcat(cur_dir,'/Data_62/',patient,'.txt');  % Complete name of file patient#.txt
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    var = load(file);                          % holds variable just loaded
    patients(counter) = {var};                 % stores patient data into cell patients
    x = strcat('a',num2str(counter));          % Creates index for structure S
    ind{counter} = x;                          % puts all indexed in ind cell array
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    patientd = strcat('patientd',num2str(ii));
    drug_file = strcat('Users/treckell/Documents/MATLAB/drugmodeltrial/Data_62/',patientd,'.txt');
    %drug_file = strcat(cur_dir,'/Drug_Data/',patient,'.txt');
    drug_data = load(drug_file);
    drugs(counter) = {drug_data};
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    counter = counter+ 1;                      % increases counter
end
S = cell2struct(patients,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
S_drug = cell2struct(drugs,ind,2);              % cell to structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
all_fitting_errors = [];
%%%%%%%%%%%%%%%%%%%%%%%%%%% Runs the fitting for the selected patients %%%%%%%%%%%%%%%%%%%%%
for i =1:totalPatients
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    %     Tdrug=[];
    %     criticaldruglevel=0.0055;
    %     tdrugcntr=1;
    %     Ydrug=[];
    %     indeces=1;
    %     for h=1:30
    %         switchequationtime{h} = 10000;
    %     end
    %     timesthishasrun=0;
    %     startedonLEU=1;
    %     tf2=1;  %t_a in paper
    %     tf3=0;  %t_b in paper
    %%%%%%%%%%%%%%%%%%%%%% Reset Global Variables %%%%%%%%%%%%%%%%%%%%%%%%%
    fprintf('Started forecasting for patient %d\n',LIST(i))
    name = ['p',num2str(LIST(i))];    % where parameters will be saved
    index = char(ind(i));             % Index to calll specific patients
    patient = S.(index);              % calls specific patient from list S
    t = patient(:,2)+1;               % time vector in days
    psa = patient(:,3);               % psa vector of values
    androgen= patient(:,4);           % androgen vector of value
    cycle_treatment = patient(:,5);
    treatment = patient(:,6);         % treatment vector of values
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CPA daily
    % LEU monthly
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    drug_data = S_drug.(index);
    t_CPA_data = drug_data(:,2)+1;
    t_LEU_data = drug_data(:,2)+1;
    CPA_inj_data = drug_data(:,3);
    LEU_inj_data = drug_data(:,4);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%% Finds periods of on and off treatment %%%%%%%%%%%%%%%%%%%%
    jj = 0;
    for a = 1:length(treatment)
        if a==1
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) - treatment(a-1) ~= 0
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        elseif treatment(a) ~= mod(jj,2) % When treatment change occurs
            jj = jj + 1;
            change(jj) = a;           % Stores time in change vector
        end
    end
    change(jj+1) = length(treatment);     % Last day of treatment
    monthly_injection = t;
    
    %% Finds length and corresponding time for each treatment cycle
    %%%%%%%%%%%%%%%%%%%%%% Bounds For Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a = max(androgen);
    b = min(androgen(change(1):change(4)));
    
    for j=1:1:30
        params(j)=Full_model_params(j);
    end
    
    x10 = params(27);
    x20 = params(28);
    
    x0 = 0; %collects init cond in a column vector (u1,u2)
    a0 = [androgen(1); 0; 0; x10; x20; psa(1); 0.9*androgen(1) ]; %(A, u1, u2, x1, x2, P, Q)
    format long
    Full_model_params;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a1ff=params(5);
    a2ff=params(6);
    a3ff=params(7);
    a4ff=params(30);
    
    tint = t(1:change(n+1));
    %     [T1_test,Y1_test] = run_model3(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection);
    
    [T1_test,Y1_test] = run_model3(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    result = [T1_test,Y1_test];
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    patientd = strcat('p',num2str(LIST));
    figure
    plot(T1_test,Y1_test(:,1),'b','LineWidth',2);
    hold on;
    %scatter(t(1:change(n+1)),androgen(1:change(n+1)),'k','LineWidth',3)
    %line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    title(strcat('Androgen Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',26);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Androgen (nmol/L)','FontSize',26);
    %legend('Androgen Equation','Data','FontSize',13);
    legend('New Androgen Model','FontSize',13);
    xlim([0 520])
    box on;
    hold off;
   % savefig(strcat(patientd,'_RPN_mdl_androgen.fig'))
    %{
    figure
    subplot(2,1,1);
    plot(T1_test,Y1_test(:,2),'k','LineWidth',0.5);
    hold on;
    box on;
    ylabel('Total Drug Mass (mg)','FontSize',26);
    title(strcat('CPA Mass for Patient ',num2str(LIST)),'FontSize',26);
    xlim([0 100]);
    
    subplot(2,1,2);
    plot(T1_test,Y1_test(:,3),'r','LineWidth',2);
    hold on;
    box on;
    xlabel('Time (Days)','FontSize',26);
    title(strcat('LEU Mass for Patient ',num2str(LIST)),'FontSize',26);
    xlim([0 100]);
    %}
    %{   
    figure
    subplot(2,1,1);
    plot(T1_test,Y1_test(:,2),'k','LineWidth',0.5);
    hold on;
    box on;
    ylabel('Total Drug Mass (mg)','FontSize',26);
    title(strcat('CPA Mass for Patient ',num2str(LIST)),'FontSize',26);
    subplot(2,1,2);
    plot(T1_test,Y1_test(:,3),'r','LineWidth',2);
    hold on;
    box on;
    xlabel('Time (Days)','FontSize',26);
    title(strcat('LEU Mass for Patient ',num2str(LIST)),'FontSize',26);
    %}
    %{
    figure
    hold on;
    box on;
    plot(T1_test,Y1_test(:,2),'k','LineWidth',0.5);
    plot(T1_test,Y1_test(:,3),'r','LineWidth',2);
    title(strcat('Total Drug Mass Fitting/Forecast for Patient ',num2str(LIST)),'FontSize',26);
    legend('CPA Mass','LEU AMount','FontSize',13)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Total Drug Mass (mg)','FontSize',26);
    ylim auto
    hold off;
    %}
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    beta1 = params(4);%0.5;
    f1 = 1./(1+Y1_test(:,2)/beta1);
    f2array=[];
    t1cntr=1;
    [T1_testrows,~]=size(T1_test);
    while t1cntr<=T1_testrows
        if startedonLEU==1
            
            if T1_test(t1cntr,1)<=switchequationtime{1}
                f2array=[f2array;((log(a4ff*T1_test(t1cntr,1)+1)).^(-T1_test(t1cntr,1).*a1ff))-((1/(1+exp(20*T1_test(t1cntr,1)))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{1} && T1_test(t1cntr,1)<=switchequationtime{2}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{1}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{1}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{2} && T1_test(t1cntr,1)<=switchequationtime{3}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{2})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{2}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{2})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{3} && T1_test(t1cntr,1)<=switchequationtime{4}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{3}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{3}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{4} && T1_test(t1cntr,1)<=switchequationtime{5}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{4})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{4}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{4})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{5} && T1_test(t1cntr,1)<=switchequationtime{6}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{5}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{5}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{6} && T1_test(t1cntr,1)<=switchequationtime{7}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{6})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{6}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{6})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{7}&& T1_test(t1cntr,1)<=switchequationtime{8}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{7}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{7}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{8} && T1_test(t1cntr,1)<=switchequationtime{9}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{8})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{8}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{8})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{9} && T1_test(t1cntr,1)<=switchequationtime{10}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{9}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{9}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{10} && T1_test(t1cntr,1)<=switchequationtime{11}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{10})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{10}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{10})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{11}&& T1_test(t1cntr,1)<=switchequationtime{12}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{11}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{11}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{12} && T1_test(t1cntr,1)<=switchequationtime{13}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{12})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{12}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{12})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{13}&& T1_test(t1cntr,1)<=switchequationtime{14}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{13}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{13}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{14} && T1_test(t1cntr,1)<=switchequationtime{15}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{14})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{14}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{14})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{15} && T1_test(t1cntr,1)<=switchequationtime{16}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{15}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{15}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{16} && T1_test(t1cntr,1)<=switchequationtime{17}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{16})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{16}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{16})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{17}&& T1_test(t1cntr,1)<=switchequationtime{18}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{17}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{17}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{18} && T1_test(t1cntr,1)<=switchequationtime{19}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{18})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{18}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{18})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{19}&& T1_test(t1cntr,1)<=switchequationtime{20}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{19}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{19}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{20} && T1_test(t1cntr,1)<=switchequationtime{21}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{20})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{20}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{20})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{21}&& T1_test(t1cntr,1)<=switchequationtime{22}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{21}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{21}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{22} && T1_test(t1cntr,1)<=switchequationtime{23}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{22})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{22}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{22})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{23}&& T1_test(t1cntr,1)<=switchequationtime{24}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{23}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{23}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{24} && T1_test(t1cntr,1)<=switchequationtime{25}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{24})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{24}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{24})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{25} && T1_test(t1cntr,1)<=switchequationtime{26}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{25}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{25}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{26} && T1_test(t1cntr,1)<=switchequationtime{27}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{26})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{26}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{26})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{27}&& T1_test(t1cntr,1)<=switchequationtime{28}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{27}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{27}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{28} && T1_test(t1cntr,1)<=switchequationtime{29}
                f2array=[f2array;((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{28})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{28}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{28})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{29}&& T1_test(t1cntr,1)<=switchequationtime{30}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{29}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{29}))))))];
                tf2=f2array(end,1);
            end
            
            
        elseif startedonLEU==0
            
            if T1_test(t1cntr,1)<=switchequationtime{1}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{1} && T1_test(t1cntr,1)<=switchequationtime{2}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{1})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{1}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{1})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{2} && T1_test(t1cntr,1)<=switchequationtime{3}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{2}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{2}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{3} && T1_test(t1cntr,1)<=switchequationtime{4}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{3})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{3}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{3})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{4} && T1_test(t1cntr,1)<=switchequationtime{5}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{4}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{4}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{5} && T1_test(t1cntr,1)<=switchequationtime{6}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{5})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{5}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{5})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{6} && T1_test(t1cntr,1)<=switchequationtime{7}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{6}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{6}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{7} && T1_test(t1cntr,1)<=switchequationtime{8}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{7})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{7}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{7})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{8} && T1_test(t1cntr,1)<=switchequationtime{9}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{8}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{8}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{9} && T1_test(t1cntr,1)<=switchequationtime{10}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{9})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{9}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{9})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{10} && T1_test(t1cntr,1)<=switchequationtime{11}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{10}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{10}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{11} && T1_test(t1cntr,1)<=switchequationtime{12}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{11})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{11}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{11})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{12} && T1_test(t1cntr,1)<=switchequationtime{13}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{12}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{12}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{13} && T1_test(t1cntr,1)<=switchequationtime{14}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{13})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{13}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{13})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{14} && T1_test(t1cntr,1)<=switchequationtime{15}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{14}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{14}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{15} && T1_test(t1cntr,1)<=switchequationtime{16}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{15})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{15}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{15})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{16} && T1_test(t1cntr,1)<=switchequationtime{17}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{16}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{16}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{17} && T1_test(t1cntr,1)<=switchequationtime{18}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{17})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{17}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{17})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{18} && T1_test(t1cntr,1)<=switchequationtime{19}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{18}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{18}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{19} && T1_test(t1cntr,1)<=switchequationtime{20}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{19})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{19}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{19})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{20} && T1_test(t1cntr,1)<=switchequationtime{21}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{20}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{20}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{21} && T1_test(t1cntr,1)<=switchequationtime{22}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{21})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{21}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{21})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{22} && T1_test(t1cntr,1)<=switchequationtime{23}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{22}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{22}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{23} && T1_test(t1cntr,1)<=switchequationtime{24}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{23})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{23}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{23})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{24} && T1_test(t1cntr,1)<=switchequationtime{25}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{24}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{24}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{25} && T1_test(t1cntr,1)<=switchequationtime{26}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{25})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{25}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{25})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{26} && T1_test(t1cntr,1)<=switchequationtime{27}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{26}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{26}))))))];
                tf2=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{27} && T1_test(t1cntr,1)<=switchequationtime{28}
                f2array=[f2array; ((log(a4ff*(T1_test(t1cntr,1)-switchequationtime{27})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{27}).*a1ff))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{27})))).*((1-tf2)/.5))];
                tf3=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{28} && T1_test(t1cntr,1)<=switchequationtime{29}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(a3ff).*exp(-a2ff.*(T1_test(t1cntr,1)-switchequationtime{28}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(a3ff)))-tf3)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{28}))))))];
                tf2=f2array(end,1);
            end
        end
        
        t1cntr=t1cntr+1;
    end
    
    F = f1.*f2array;
    
    figure
    hold on;
    plot(T1_test,f1,'k','LineWidth',5);
    plot(T1_test,f2array,'r','LineWidth',3);
    plot(T1_test,F,'g:','LineWidth',4);
    %set(gca,'FontSize',17);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Drug Effect on Testes Androgen','FontSize',20);
    box on;
    title(strcat('Drug Effect on Testes Androgen Fit/Forecast for Patient ',num2str(LIST)),'FontSize',24);
    legend('f_C (CPA Effect)','f_L (LEU Effect)','F (overall drug effect)','FontSize',13)
    %line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    xlim([0 520])
    hold off;
     
    %savefig(strcat(patientd,'_RPN_mdl_DrugEffect.fig'))
     
    figure
    plot(T1_test,Y1_test(:,6),'b','LineWidth',2);
    hold on;
    %scatter(t(1:change(n+1)),psa(1:change(n+1)),'k','LineWidth',3)
    %line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    title(strcat('PSA Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',26);
    xlim([0 520])
    xlabel('Time (Days)','FontSize',26);
    ylabel('PSA (\mug/L)','FontSize',26);
    %legend('Model','Data','FontSize',13);
    legend('New PSA Model','FontSize',13);
    box on;
    hold off;
    
    %savefig(strcat(patientd,'_RPN_mdl_PSA.fig'))
    %{
    figure
    plot(T1_test,Y1_test(:,4),'k','LineWidth',3);
    hold on;
    plot(T1_test,Y1_test(:,5),'r','LineWidth',3);
    %scatter(t(1:change(n+1)),psa(1:change(n+1)),'k','LineWidth',3)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    line([280 280],ylim,'linewidth',1,'Color', [0 0 0]);
    line([868 868],ylim,'linewidth',1,'Color', [0 0 0]);
    line([1115 1115],ylim,'linewidth',1,'Color', [0 0 0]);
    line([1806 1806],ylim,'linewidth',1,'Color', [0 0 0]);
    title(strcat('Cancer Cell Populations Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',22);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Volume of Populations (L)','FontSize',26);
    legend('Androgen Dependent Cell Pop.','Androgen Independent Cell Pop.','FontSize',10);
    box on;
    hold off;
    %}
    %%%%%%%%%%%%%%%%%%%%%%%%%%% End Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Save Parameter Values %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %par_store(:,i) = params; % stores parameters in a matrix to be used later for predictions and errors
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Calculate Average Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %     fitting_error = objective3(params,psa,androgen,t,change,x0,a0,n,model,monthly_injection);
    
    fitting_error = objective3(params,psa,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    all_fitting_errors = [all_fitting_errors; LIST fitting_error];
    fprintf('Finished fitting for patient %d\n',LIST)
    all_fitting_errors
end

average_fitting_error = sum(all_fitting_errors(:,2))/length(all_fitting_errors(:,2));
all_fitting_errors = [all_fitting_errors; -1 average_fitting_error];
fprintf('Average fitting error: %d \n',average_fitting_error);

end

%%
%%%%%%%%%%%%%%%%%  Minimizes the Error %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function [err]= objective3(params,psa_data,and_data,tdata,change,x0,a0,n,model,monthly_injection)
function [err]= objective3(params,psa_data,and_data,tdata,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
%{
     This function serves as the objective function that fmincon uses to find
     optimal parameter values.
     params  =  vector of parameters to fit
     psadata =  psa data
     change  =  vecotor that with the time steps at which treatmet is switched
     tdata   =  time data
     n       =  the number of periods of treatment to fit
%}
and_data = and_data(change(1):change(n+1));
psa_data = psa_data(change(1):change(n+1));
% x0 = 0;
% a0 = [and_data(1); 0; 0;];
[T1run,Y1run] = run_model3(params,tdata,change,x0,a0,n,model,psa_data,and_data,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);

% [T1run,Y1run] = run_model3(params,tdata,change,x0,a0,n,model,and_data,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% MSE %%%%%%%%%%%%%%%%%%%%%%%%%%%
tint = tdata(change(1):change(n+1));

[t_data_indices, t_indices] = indices_finder3(tint,T1run);

AND = Y1run(t_indices,1);
PSA = Y1run(t_indices,6);
and_data = and_data(t_data_indices);
psa_data = psa_data(t_data_indices);
erra = sum((AND-and_data).^2)/length(AND); %real(AND)
errp = sum((PSA-psa_data).^2)/length(PSA);

err = erra + errp;             %             err = errp + erra;
end

%%%%%%%%%%%%%%%%  Runs the Model and Generates synthetic data %%%%%%%%%%%%
function [t,y] = run_model3(params,tdata,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
% function [t,y] = run_model3(params,tdata,change,x0,a0,n,model,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)
global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU tf2 tf3 timesthishasrun options Whenfittingstopped
Tdrug=[];
criticaldruglevel=0.0055;
tdrugcntr=1;
Ydrug=[];
indeces=1;
for h=1:58
    switchequationtime{h} = 10000;
end
timesthishasrun=0;
startedonLEU=1;
tf2=1;  %t_a in paper
tf3=1;  %t_b in paper

y = [];                                     % Initial vector for solution
t = [];
y_D=[];
t_D=[];
%tint = tdata(change(n+1));                   % Time interval to run solution
monthly_index = 1;
int_monthly_index = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake = 1:1:tdata(change(n+1));
change_monthly_intake = monthly_injection(change(1):change(n+1));
monthly_injection_D=monthly_injection;
change_D=change;
tdata_D=tdata;
monthly_index_D = 1;
int_monthly_index_D = 1; % initial monthly index if < 2, then + 200 to u1
change_daily_intake_D = 1:1:tdata_D(change_D(n+1));
% change_monthly_intake_D = monthly_injection_D(change_D(1):change_D(n+1));
% Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% change_monthly_intake_D = monthly_injection_D(change_D(1):change_D(n+1));
% monthly_injection_D=monthly_injection;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% This first set ode and conditional statements is simply to find
%%% where the f2 should switch from one equation to the other based on
%%% the critical drug level

if timesthishasrun<50
    for k = 1:n
        tspan_D = tdata_D(change_D(k)):1:(tdata_D(change_D(k+1))-1);
        u = 1 - mod(k,2);
        params(29) = u;
        if u == 0
            %if k == 1
            %x0(2) = x0(2) + 100;
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     x0(1) = x0(1) + 7.5; %u2
                %
                %                     monthly_index_D = monthly_index_D + 1;
                %                     int_monthly_index_D = int_monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % LEU Monthly Drug
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    x0;
                    x0(1) = x0(1) + LEU_inj_data(LEU_indicator); %u2
                    
                    LEU_indicator = LEU_indicator + 1;
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel3(t,x,params),timespan_D,x0,options);
                %[Trundr,Yrundr]
                
                %PUT IN CHECKING LOOP FOR T TO SEE IF A NUMBER IS
                %REPEATEAD BEFORE ADDING
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                end
                
                x0=[Yrun(end,1)];
                
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             int_monthly_index_D = 1;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        elseif u == 1
            for mm = tspan_D %tdata(change(k)):1:(tdata(change(k+1))-1)
                timespan_D = change_daily_intake_D(mm):1:change_daily_intake_D(mm+1);
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % do patients receive their first LEU in 1st day?
                %                 if change_daily_intake_D(mm) == change_monthly_intake_D(monthly_index_D)...
                %                         || change_daily_intake_D(mm) == (change_monthly_intake_D(monthly_index_D)-1)
                %                     monthly_index_D = monthly_index_D + 1;
                %                 end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                if change_daily_intake_D(mm) == t_LEU_data(LEU_indicator)
                    LEU_indicator = LEU_indicator + 1;
                end
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                
                
                %NEED TO ADD SAME SECTION AS ABOVE HERE
                
                [Trun,Yrun]=ode15s(@(t,x) druglevel3(t,x,params),timespan_D,x0,options);
                %[Trundr,Yrundr]
                i=1;
                [Trunrows,~]=size(Trun);
                if timesthishasrun<50
                    if isempty(Tdrug)==1
                        Tdrug=[Tdrug;Trun];
                        Ydrug=[Ydrug;Yrun];
                    else
                        while i<=Trunrows
                            r=1;
                            if isempty(find(Tdrug==Trun(i,1)))==1
                                Tdrug=[Tdrug;Trun(i,1)];
                                Ydrug=[Ydrug;Yrun(i,1)];
                            end
                            i=i+1;
                        end
                    end
                    
                    %[Tdrug,Ydrug]
                    [Tdrows,~]=size(Tdrug);
                    
                    while tdrugcntr<=Tdrows
                        if Ydrug(tdrugcntr,1)>=criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                imdoingnothing=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif ((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) || (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel))
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                end
                            end
                        end
                        
                        tdrugcntr=tdrugcntr+1;
                    end
                    
                end
                x0=[Yrun(end,1)];
                %                 if k < n
                y_D = [y_D; Yrun(1:end-1,:)]; %#ok<AGROW>
                t_D = [t_D; Trun(1:end-1,:)];
                %                 elseif k == n
                %                     y_D = [y_D; Yrun(1:end,:)];   %#ok<AGROW>
                %                     t_D = [t_D; Trun(1:end,:)];
                %                 end
            end
            
        end
    end
    y_D = [y_D; Yrun(end,:)];
    t_D = [t_D; Trun(end,:)];
    
    
    
    % disp('switch 1 is')
    switchequationtime{1};
    % disp('switch 2 is')
    switchequationtime{2};
    % disp('switch 3 is')
    switchequationtime{3};
    % disp('switch 4 is')
    switchequationtime{4};
    % disp('switch 5 is')
    switchequationtime{5};
    % disp('switch 6 is')
    switchequationtime{6};
    % disp('switch 7 is')
    switchequationtime{7};
    % disp('switch 8 is')
    switchequationtime{8};
    % disp('switch 9 is')
    switchequationtime{9};
    % disp('switch 10 is')
    switchequationtime{10};
    % disp('switch 11 is')
    switchequationtime{11};
    % disp('switch 12 is')
    switchequationtime{12};
    % disp('switch 13 is')
    switchequationtime{13};
    % disp('switch 14 is')
    switchequationtime{14};
    % disp('switch 15 is')
    switchequationtime{15};
    % disp('switch 16 is')
    switchequationtime{16};
    % disp('switch 17 is')
    switchequationtime{17};
    % disp('switch 18 is')
    switchequationtime{18};
    % disp('switch 19 is')
    switchequationtime{19};
end
timesthishasrun=timesthishasrun+1;
%disp('how many times has this run')
timesthishasrun;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CPA_indicator = 1;
LEU_indicator = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% This second set of ode's is actually solving for Androgen

for k = 1:n
    tspan = tdata(change(k)):1:(tdata(change(k+1))-1);
    u = 1 - mod(k,2);
    params(29) = u;
    if u == 0
        %if k == 1
        %x0(2) = x0(2) + 100;
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %             if int_monthly_index <= 2
            %
            %                 a0(2) = a0(2) + 200;
            %
            %             else
            %                 % u1
            %                 a0(2) = a0(2) + 100;
            %             end
            %
            %             %x0
            %             % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 %u2
            %                 a0(3) = a0(3) + 7.5;
            %                 monthly_index = monthly_index + 1;
            %                 int_monthly_index = int_monthly_index + 1;
            %             end
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % CPA Daily Drug
                
            if CPA_inj_data(CPA_indicator) ~= 0                         % If-statement to avoid numerical error
                    a0(2) = a0(2) + CPA_inj_data(CPA_indicator);
            end

            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)

                CPA_indicator = CPA_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % LEU Monthly Drug
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                if LEU_inj_data(LEU_indicator) ~= 0
                    a0(3) = a0(3) + LEU_inj_data(LEU_indicator);
                end
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop3(t,a,params),timespan,a0,options);
            %[Trun,Yrun]
            a0 = Yrun(end,:); %[Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)]; %#ok<AGROW>
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];   %#ok<AGROW>
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %         int_monthly_index = 1;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif u == 1
        for mm = tspan %tdata(change(k)):1:(tdata(change(k+1))-1)
            timespan = change_daily_intake(mm):1:change_daily_intake(mm+1);
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % do patients receive their first LEU in 1st day?
            %             if change_daily_intake(mm) == change_monthly_intake(monthly_index)...
            %                     || change_daily_intake(mm) == (change_monthly_intake(monthly_index)-1)
            %                 monthly_index = monthly_index + 1;
            %             end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            if change_daily_intake(mm) == t_CPA_data(CPA_indicator)
                
                CPA_indicator = CPA_indicator + 1;
                
            end
            
            
            if change_daily_intake(mm) == t_LEU_data(LEU_indicator)
                
                LEU_indicator = LEU_indicator + 1;
                
            end
            
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            [Trun,Yrun]=ode15s(@(t,a) newTwo_pop3(t,a,params),timespan,a0,options);
            %[Trun,Yrun]
            a0 = Yrun(end,:); %[Yrun(end,1),Yrun(end,2),Yrun(end,3)];
            %             if k < n
            y = [y; Yrun(1:end-1,:)];
            t = [t; Trun(1:end-1,:)];
            %             elseif k == n
            %                 y = [y; Yrun(1:end,:)];
            %                 t = [t; Trun(1:end,:)];
            %             end
        end
        
    end
end
y = [y; Yrun(end,:)];
t = [t; Trun(end,:)];
end


%% Drug Level of u2 (used to find values for which f2 equation will switch)
function dx = druglevel3(t,x,params)
%%%%%%%%%%%%%%%% drug model parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta2 = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDelta2*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end


%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop3(t,a,params)
global switchequationtime startedonLEU tf2 tf3
%%%%%%%%%%%%%%%%%%%% Drug Model Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta = params(1);
dDelta1 = params(2);
dDelta2 = params(3);
dBeta1 = params(4);
a1f=params(5);
a2f=params(6);
a3f=params(7);
gamma1 = params(8);
gamma2 = params(9);
A0 = params(10);

%%%%%%%%%%%%%%%%%%%% Tin Impact Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mu1 = params(11);   mu2 = params(12);
q1 = params(13);    q2 = params(14);
b = params(15);     sigma = params(16);
epsilon = params(17);
d1 = params(18);    d2 = params(19);
dd1 = params(20);   dd2 = params(21);
R1 = params(22);    R2 = params(23);
c = params(24);     K = params(25);
m = params(26);

u = params(29);
a4f=params(30);


%separates solutions
A = a(1); u1 = a(2); u2 = a(3); x1 = a(4); x2 = a(5); P = a(6); Q = a(7);
%%%%%%%%%%%%%%%%%%%  Shortcuts %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Drug Model
% Drug 1 Effectiveness
f1 = 1/(1 + (u1/dBeta1));
%%%%%% Tin Impact model
% Droop Equation Growth Rate
if q1>Q
    ux1 = 0;
else
    ux1 = mu1*(1 - abs(q1)/Q);
end
if q2 > Q
    ux2 = 0;
else
    ux2 = mu2*(1 - abs(q2)/Q);
end
% Death rate dues to intracellular androgen
Dx1 = d1*R1/(Q+R1);    Dx2 = d2*R2/(Q+R2);
% Cell transformation
lambda = c*K/(Q + K);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points
if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(a4f*t+1)).^(-t.*a1f))-((1/(1+exp(20*t))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{1})))));
        tf2=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(a4f*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*a1f))-((1/(1+exp(20*(t-switchequationtime{2})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{3})))));
        tf2=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(a4f*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*a1f))-((1/(1+exp(20*(t-switchequationtime{4})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{5})))));
        tf2=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(a4f*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*a1f))-((1/(1+exp(20*(t-switchequationtime{6})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{7})))));
        tf2=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(a4f*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*a1f))-((1/(1+exp(20*(t-switchequationtime{8})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{9})))));
        tf2=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(a4f*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*a1f)-((1/(1+exp(20*(t-switchequationtime{10})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{11})))));
        tf2=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(a4f*(t-switchequationtime{12})+tf2)).^(-(t-switchequationtime{12}).*a1f)-((1/(1+exp(20*(t-switchequationtime{12})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{13})))));
        tf2=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(a4f*(t-switchequationtime{14})+tf2)).^(-(t-switchequationtime{14}).*a1f)-((1/(1+exp(20*(t-switchequationtime{14})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{15})))));
        tf2=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(a4f*(t-switchequationtime{16})+tf2)).^(-(t-switchequationtime{16}).*a1f)-((1/(1+exp(20*(t-switchequationtime{16})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{17})))));
        tf2=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(a4f*(t-switchequationtime{18})+tf2)).^(-(t-switchequationtime{18}).*a1f)-((1/(1+exp(20*(t-switchequationtime{18})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{19})))));
        tf2=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(a4f*(t-switchequationtime{20})+tf2)).^(-(t-switchequationtime{20}).*a1f)-((1/(1+exp(20*(t-switchequationtime{20})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{21})))));
        tf2=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(a4f*(t-switchequationtime{22})+tf2)).^(-(t-switchequationtime{22}).*a1f)-((1/(1+exp(20*(t-switchequationtime{22})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{23})))));
        tf2=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(a4f*(t-switchequationtime{24})+tf2)).^(-(t-switchequationtime{24}).*a1f)-((1/(1+exp(20*(t-switchequationtime{24})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{25})))));
        tf2=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(a4f*(t-switchequationtime{26})+tf2)).^(-(t-switchequationtime{26}).*a1f)-((1/(1+exp(20*(t-switchequationtime{26})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{27})))));
        tf2=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(a4f*(t-switchequationtime{28})+tf2)).^(-(t-switchequationtime{28}).*a1f)-((1/(1+exp(20*(t-switchequationtime{28})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{29})))));
        tf2=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(a4f*(t-switchequationtime{30})+tf2)).^(-(t-switchequationtime{30}).*a1f)-((1/(1+exp(20*(t-switchequationtime{30})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{31}&& t<=switchequationtime{32}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{31}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{31})))));
        tf2=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(log(a4f*(t-switchequationtime{32})+tf2)).^(-(t-switchequationtime{32}).*a1f)-((1/(1+exp(20*(t-switchequationtime{32})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{33}&& t<=switchequationtime{34}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{33}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{33})))));
        tf2=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(log(a4f*(t-switchequationtime{34})+tf2)).^(-(t-switchequationtime{34}).*a1f)-((1/(1+exp(20*(t-switchequationtime{34})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{35}&& t<=switchequationtime{36}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{35}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{35})))));
        tf2=f2;
    elseif t>switchequationtime{36} && t<=switchequationtime{37}
        f2=(log(a4f*(t-switchequationtime{36})+tf2)).^(-(t-switchequationtime{36}).*a1f)-((1/(1+exp(20*(t-switchequationtime{36})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{37}&& t<=switchequationtime{38}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{37}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{37})))));
        tf2=f2;
    elseif t>switchequationtime{38} && t<=switchequationtime{39}
        f2=(log(a4f*(t-switchequationtime{38})+tf2)).^(-(t-switchequationtime{38}).*a1f)-((1/(1+exp(20*(t-switchequationtime{38})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{39}&& t<=switchequationtime{40}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{39}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{39})))));
        tf2=f2;
    elseif t>switchequationtime{40} && t<=switchequationtime{41}
        f2=(log(a4f*(t-switchequationtime{40})+tf2)).^(-(t-switchequationtime{40}).*a1f)-((1/(1+exp(20*(t-switchequationtime{40})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{41}&& t<=switchequationtime{42}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{41}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{41})))));
        tf2=f2;
    elseif t>switchequationtime{42} && t<=switchequationtime{43}
        f2=(log(a4f*(t-switchequationtime{42})+tf2)).^(-(t-switchequationtime{42}).*a1f)-((1/(1+exp(20*(t-switchequationtime{42})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{43}&& t<=switchequationtime{44}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{43}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{43})))));
        tf2=f2;
    elseif t>switchequationtime{44} && t<=switchequationtime{45}
        f2=(log(a4f*(t-switchequationtime{44})+tf2)).^(-(t-switchequationtime{44}).*a1f)-((1/(1+exp(20*(t-switchequationtime{44})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{45}&& t<=switchequationtime{46}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{45}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{45})))));
        tf2=f2;
    elseif t>switchequationtime{46} && t<=switchequationtime{47}
        f2=(log(a4f*(t-switchequationtime{46})+tf2)).^(-(t-switchequationtime{46}).*a1f)-((1/(1+exp(20*(t-switchequationtime{46})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{47}&& t<=switchequationtime{48}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{47}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{47})))));
        tf2=f2;
    elseif t>switchequationtime{48} && t<=switchequationtime{49}
        f2=(log(a4f*(t-switchequationtime{48})+tf2)).^(-(t-switchequationtime{48}).*a1f)-((1/(1+exp(20*(t-switchequationtime{48})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{49}&& t<=switchequationtime{50}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{49}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{49})))));
        tf2=f2;
    elseif t>switchequationtime{50} && t<=switchequationtime{51}
        f2=(log(a4f*(t-switchequationtime{50})+tf2)).^(-(t-switchequationtime{50}).*a1f)-((1/(1+exp(20*(t-switchequationtime{50})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{51}&& t<=switchequationtime{52}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{51}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{51})))));
        tf2=f2;
    elseif t>switchequationtime{52} && t<=switchequationtime{53}
        f2=(log(a4f*(t-switchequationtime{52})+tf2)).^(-(t-switchequationtime{52}).*a1f)-((1/(1+exp(20*(t-switchequationtime{52})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{53}&& t<=switchequationtime{54}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{53}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{53})))));
        tf2=f2;
    elseif t>switchequationtime{54} && t<=switchequationtime{55}
        f2=(log(a4f*(t-switchequationtime{54})+tf2)).^(-(t-switchequationtime{54}).*a1f)-((1/(1+exp(20*(t-switchequationtime{54})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{55}&& t<=switchequationtime{56}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{55}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{55})))));
        tf2=f2;
    elseif t>switchequationtime{56} && t<=switchequationtime{57}
        f2=(log(a4f*(t-switchequationtime{56})+tf2)).^(-(t-switchequationtime{56}).*a1f)-((1/(1+exp(20*(t-switchequationtime{56})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{57}&& floor(t)<=switchequationtime{58}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{57}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(20.*(t-switchequationtime{57})))));
        tf2=f2;
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t)))));
        tf2=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(a4f*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*a1f))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        tf2=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(a4f*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*a1f))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        tf2=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(a4f*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*a1f))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        tf2=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(a4f*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*a1f))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        tf2=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(a4f*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*a1f))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        tf2=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(a4f*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*a1f))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        tf2=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(a4f*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*a1f))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        tf2=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(a4f*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*a1f))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        tf2=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(a4f*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*a1f))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        tf2=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(a4f*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*a1f))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        tf2=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(a4f*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*a1f))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        tf2=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(a4f*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*a1f))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        tf2=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(a4f*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*a1f))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        tf2=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(a4f*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*a1f))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        tf2=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(a4f*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*a1f))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        tf2=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(a4f*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*a1f))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        tf2=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(a4f*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*a1f))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-tf2)/.5));
        tf3=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(a3f).*exp(-a2f.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(a3f)))-tf3)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        tf2=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(a4f*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*a1f))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-tf2)/.5));
        tf3=f2;
    end
    
end

F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dA = gamma2 + gamma1*(1 - A/A0)*F - dDelta*A;
du1 = - dDelta1*u1;
du2 = - dDelta2*u2;
dx1 = ux1*x1 - Dx1*x1 - dd1*x1*x1 - lambda*x1;
dx2 = ux2*x2 - Dx2*x2 - dd2*x2*x2 + lambda*x2;
dP  = b*Q + sigma*Q*(x1 + x2) - epsilon*P;
dQ  = m*(A-Q) - (ux1*Q*x1 + ux2*Q*x2)/(x1+x2);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
da = [dA; du1; du2; dx1; dx2; dP; dQ];

end

%% Find indeces
function [t_data_indices, t_indices] = indices_finder3(t_data,t)
[~,t_indices] = intersect(t,t_data,'stable');
[~,t_data_indices] = intersect(t_data,t,'stable');
% [~,t_data_indices] = intersect(t_data,t(t_indices),'stable');
end

