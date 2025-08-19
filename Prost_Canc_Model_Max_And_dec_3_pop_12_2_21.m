    
function [out] =  fitting_androgen_model_1_additional_param

global ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU t_b timesthishasrun t_a error_method weight change_androgen Whenfittingstopped LIST min_sens_rec_period min_desns_time switch_occurence timeondrug

%{
    This file uses model 1 and fits based off of drug level, takes the patients
    numbers from variable LIST and performs parameter estimation using fmincon. 
    Parameters are stored for each patient in p#.mat, and for every patient 
    in par_all.mat.

    Androgen is fit first then PSA from the known data. Then with all
    parameters solved for the model, it is used to forecast the rest of the
    of the time period.
    
    In this first function only the Androgen parameters are being fit and
    solved for. 

    Parameter estimation can be done for one_pop,two_pop,portz,and hirata models.

    Trevor Reckell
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
    ,1e-13,'MaxIter',2000,'MaxFunEvals',3000);
% options = optimset('Algorithm','interior-point','TolX',1e-2,'TolFun',1e-2,'TolCon'...
%     ,1e-2,'MaxIter',20,'MaxFunEvals',20);
change_androgen = 1;% Old model androgen eqn    = 0
% New model with 1 - A/A_m   = 1
% New model with A_m - A     = 2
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
nParams = 13;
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

%LIST = 15;
Whenfittingstopped=1;
%14, 1153,    15, 837,     29, 1115,     55, 835,     33,613    37,1083
%28, 931      79, 742      50, 938      1,665       93,917      39,742
%77,735        106,1029    58,931       6,1140
LISTD=15;
%LISTD=[1,6,15,17,19,28,29,36,37,51,52,54,55,60,75,77,100];
fitstopped=[665,1140,837,1201,985,931,1115,852,1083,783,683,845,835,813,779,735,775];
fitstopped=837;
[numRowslstd,numColslstd] = size(LISTD);
for runner=1:1:numColslstd
    LIST=LISTD(1,runner)
Whenfittingstopped=fitstopped(1,runner);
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
    min_sens_rec_period=14;
    min_desns_time=10;
    switch_occurence=0;
    for h=1:40
        switchequationtime{h} = 10000;
    end
    timeondrug=0;
    timesthishasrun=0;
    startedonLEU=1;
    t_b=1;  
    t_a=1;  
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
    change(jj+1) = length(treatment);% Last day of treatment
   
    monthly_injection = t;
    %Whenfittingstopped = t(change(n-2+1));
    %% Finds length and corresponding time for each treatment cycle
    %%%%%%%%%%%%%%%%%%%%%% Bounds For Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a = max(androgen);
    b = min(androgen(change(1):change(4)));
    
    % Delta            % DeltaC             % DeltaL
    LB(1) = 0.03;    LB(2) = 0.3;        LB(3) = 0.05;
    UB(1) = 0.09;    UB(2) = 0.7;        UB(3) = 0.16;
    % Beta1            % alpha2              % alpha4
   % LB(4) = 0.019987153995;     LB(5) = 0.289087836144;       LB(6) = 0.115278665412;
   % UB(4) = 0.019987153995;     UB(5) = 0.289087836144;       UB(6) = 0.115278665412;
    LB(4) = 0.01;     LB(5) = 0.1;       LB(6) = 0.1;
    UB(4) = 0.05;     UB(5) = 0.3;       UB(6) = 0.4;
    
    % alpha3             % gamma1             % gamma2
    %LB(7) = 0.897805065333;        LB(8) = 0.9;        LB(9) = 0.01;
    %UB(7) = 0.897805065333;        UB(8) = 7;          UB(9) = 0.1;
    LB(7) = 0;        LB(8) = 0.9;        LB(9) = 0.01;
    UB(7) = 2.5;      UB(8) = 7;          UB(9) = 0.1;
    
    % A_m                % u               %alpha1
    LB(10) = a*0.5;      LB(11) = 0;       LB(12)=0.10;%LB(12)= 0.432209273780; 
    UB(10) = a*1.5;      UB(11) = 0;      UB(12)=0.45;% UB(12)= 0.432209273780;
    % A_d
    LB(13) = .0005;
    UB(13) = .003;
    
   Known_pat_param=[0.053971326050203   0.697532949126980   0.140829758732898   0.049823308891775   0.287075847664277   0.100002311084752...
1.372751030248839   0.900048784554349   0.025905208852193  16.397518669513957   0.246557367130911   0.160356977045714...
0.289927920071870   0.199996377898026   0.000182422835582   0.998983735943437   0.041243398348178   0.006348933736904...
0.001363483703918  17.207818562883581   1.001023586731710   0.330763814791583   3.211462268648584   0.000945227916804...
1.349543803545674   0.039506604799765   0.014499674870364   0.000504999126875                   0   0.436726084286318...
0.000852522575332   0.299751655867464   0.009525478548729   0.008866717314756  25.064958801653283   3.013995893499509...
0.000100026474657   0.000115829494806   0.000747253999344];

for test=1:1:10
    LB(test)=Known_pat_param(1,test);
    UB(test)=Known_pat_param(1,test);
end
    LB(12)=Known_pat_param(1,30);
    UB(12)=Known_pat_param(1,30);
    LB(13)=Known_pat_param(1,31);
    UB(13)=Known_pat_param(1,31);
    %LB(13) = (a-5)/1000;
    %UB(13) = (a+5)/1000;
    
    %LB(13) = 0.001;
    %UB(13) = 0.03;
    %}
    %{
    LB(1)=0.053971326050203;
    UB(1)=0.053971326050203;
    LB(2)=0.697532949126980;
    UB(2)=0.697532949126980;
    LB(3)=0.140829758732898;
    UB(3)=0.140829758732898;
    LB(4)=0.049823308891775;
    UB(4)=0.049823308891775;
    LB(5)=0.292436909604270;
    UB(5)=0.292436909604270;
    LB(6)=0.393898200974755;
    UB(6)=0.393898200974755;
    LB(7)=1.687141373457382;
    UB(7)=1.687141373457382;
    LB(8)=6.863830295002891;
    UB(8)=6.863830295002891;
    LB(9)=0.018374201643775;
    UB(9)=0.018374201643775;
    LB(10)=17.635354875872807;
    UB(10)=17.635354875872807;
    LB(11)=0;
    UB(11)=0;
    LB(12)=0.441675434102772;
    UB(12)=0.441675434102772;
    LB(13)=0.441675434102772;
    UB(13)=0.441675434102772;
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
    alphalpha4=params(5);
    alpha4f=params(6);
    alpha3f=params(7);
    alphalpha2=params(12);
    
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
global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU t_b timesthishasrun min_sens_rec_period min_desns_time switch_occurence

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

if timesthishasrun<70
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
    y_D = [y_D; Yrun(end,:)]; %#ok<AGROW>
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
dDeltaL = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDeltaL*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end


%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop(t,a,params)
global switchequationtime startedonLEU t_b t_a change_androgen timeondrug
dDelta = params(1); %0.0495;%p(19); 0.0495;
dDeltaC = params(2); %0.5;%p(20);
dDeltaL = params(3); %0.06;%p(21);
dBeta1 = params(4); %0.5;%p(22);
%dBeta2 = 0.05;%params(5); %0.05;%p(23);
%dBeta3 = 0.1;%params(6); %0.1;%p(24);
%dAlpha1 = params(7); %1;%p(26); % 1
alpha2=params(5);
alpha4=params(6);
alpha3=params(7);
alpha1=params(12);
gamma1 = params(8); %0.9
gamma2 = params(9); %0.045;
A_m = params(10);
A_d = params(13);
%separates solutions
A = a(1); u1 = a(2); u2 = a(3);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
f1 = 1/(1 + (u1/dBeta1));

%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points
if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(alpha1*t+1)).^(-t.*alpha2))-((1/(1+exp(30*t))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{1})))));
        t_b=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(alpha1*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{2})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 2:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{3})))));
        t_b=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(alpha1*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{4})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 4:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;   
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{5})))));
        t_b=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(alpha1*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{6})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 6:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{7})))));
        t_b=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(alpha1*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{8})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 8:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{9})))));
        t_b=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(alpha1*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{10})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 10:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{11})))));
        t_b=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(alpha1*(t-switchequationtime{12})+t_b)).^(-(t-switchequationtime{12}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{12})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 12:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{13})))));
        t_b=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(alpha1*(t-switchequationtime{14})+t_b)).^(-(t-switchequationtime{14}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{14})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 14:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{15})))));
        t_b=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(alpha1*(t-switchequationtime{16})+t_b)).^(-(t-switchequationtime{16}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{16})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 16:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{17})))));
        t_b=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(alpha1*(t-switchequationtime{18})+t_b)).^(-(t-switchequationtime{18}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{18})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 18:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{19})))));
        t_b=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(alpha1*(t-switchequationtime{20})+t_b)).^(-(t-switchequationtime{20}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{20})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 20:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{21})))));
        t_b=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(alpha1*(t-switchequationtime{22})+t_b)).^(-(t-switchequationtime{22}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{22})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 22:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{23}&& t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{23})))));
        t_b=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(alpha1*(t-switchequationtime{24})+t_b)).^(-(t-switchequationtime{24}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{24})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 24:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{25}&& t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{25})))));
        t_b=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(alpha1*(t-switchequationtime{26})+t_b)).^(-(t-switchequationtime{26}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{26})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 26:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{27}&& t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{27})))));
        t_b=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(alpha1*(t-switchequationtime{28})+t_b)).^(-(t-switchequationtime{28}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{28})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 28:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{29}&& t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{29})))));
        t_b=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(alpha1*(t-switchequationtime{30})+t_b)).^(-(t-switchequationtime{30}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{30})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 30:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t)))));
        t_b=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(alpha1*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t-switchequationtime{1};
 
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        t_b=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(alpha1*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-t_b)/.5));
        t_a=f2;     
        tods=switchequationtime{1};
            for tcdown = 3:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;   
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        t_b=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(alpha1*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 5:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        t_b=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(alpha1*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 7:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        t_b=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(alpha1*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 9:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        t_b=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(alpha1*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 11:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        t_b=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(alpha1*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 13:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        t_b=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(alpha1*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 15:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        t_b=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(alpha1*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 17:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        t_b=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(alpha1*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 19:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        t_b=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(alpha1*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 21:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        t_b=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(alpha1*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 23:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        t_b=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(alpha1*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 25:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        t_b=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(alpha1*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 27:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        t_b=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(alpha1*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 29:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        t_b=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(alpha1*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 31:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        t_b=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(alpha1*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 33:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        t_b=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(alpha1*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 35:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    end
end
A_2=A_m*exp(-A_d*timeondrug);
%A_2=-A_d*timeondrug+A_m;
if A_2<2 
error('max androgen below 2')
end
% if A_2<A
%     A_2
%     A
%     A_m
%     timeondrug
%     t
% error('max androgen below A')
% end
F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if change_androgen == 0
    dA = gamma2 + gamma1*(A_2 - A) - gamma1*A_m*(1-F);
elseif change_androgen == 1
    dA = gamma2 + gamma1*(1 - A/A_2)*F - dDelta*A;
elseif change_androgen == 2
    dA = gamma2 + gamma1*(A_2 - A)*F - dDelta*A;
end
du1 = - dDeltaC*u1;
du2 = - dDeltaL*u2;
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
global Full_model_params ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU...
    t_b timesthishasrun t_a error_method weight change_androgen LIST min_sens_rec_period switch_occurence timeondrug...
    comp_mat_off comp_mat_on
switch_occurence=0;
timeondrug=0;
% comp_mat_off=[0,0.7,0.4;0.7,0,0.5;0.6,0.9,0];
% comp_mat_on=[0,0.6,0.9;0.7,0,0.5;0.7,0.4,0];
%{
    This function fits the PSA from the "known" data section with the use 
    of the solved parameters used in the Androgen equations.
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
    ,1e-14,'MaxIter',2000,'MaxFunEvals',4000);
% options = optimset('Algorithm','interior-point','TolX',1e-2,'TolFun',1e-2,'TolCon'...
%     ,1e-2,'MaxIter',20,'MaxFunEvals',20);
n = 3;              % Number of fitting cycles
model = 'full_androgen_model';
nParams = 39;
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
    %     t_b=1;  %t_a in paper
    %     t_a=0;  %t_b in paper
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
    
    % dDelta                        % dDeltaC                        % dDeltaLd
    LB(1) = ANDROGEN_params(1);    LB(2) = ANDROGEN_params(2);       LB(3) = ANDROGEN_params(3);
    UB(1) = ANDROGEN_params(1);    UB(2) = ANDROGEN_params(2);       UB(3) = ANDROGEN_params(3);
    % Beta1                          % alpha2                          % alpha4
    LB(4) = ANDROGEN_params(4);    LB(5) = ANDROGEN_params(5);       LB(6) = ANDROGEN_params(6);
    UB(4) = ANDROGEN_params(4);    UB(5) = ANDROGEN_params(5);       UB(6) = ANDROGEN_params(6);
    % alpha3                           % gamma1                             % gamma2
    LB(7) = ANDROGEN_params(7);    LB(8) = ANDROGEN_params(8);       LB(9) = ANDROGEN_params(9);
    UB(7) = ANDROGEN_params(7);    UB(8) = ANDROGEN_params(8);       UB(9) = ANDROGEN_params(9);
    % A_m                               %alpha1                     %A_d
    LB(10) = ANDROGEN_params(10);    LB(30)= ANDROGEN_params(12);   LB(31)= ANDROGEN_params(13);
    UB(10) = ANDROGEN_params(10);    UB(30)= ANDROGEN_params(12);   UB(31)= ANDROGEN_params(13);
    
    % mu1                       % mu2                     % q1              % q2
    LB(11) = (0.278*0.9)*0.5; LB(12) = (0.355*0.9)*0.5; LB(13) = 2*b;    LB(14) = .1*b;%LB(14) = 0.353631855626; 
            %=0.001;         = 0.001;             
    UB(11) = (0.278*0.9);    UB(12) = (0.355*0.9);      UB(13) = 4*b;    UB(14) = 2*b;%UB(14) = 0.353631855626;
           % = 0.09;         = 0.09;
   
    % b               % sigma             % epsilon
    %LB(15) = 0.020194627173;  LB(16) = 0.001;     LB(17) = 0.0001;
    %UB(15) = 0.020194627173;     UB(16) = 1;         UB(17) = 0.1;
    LB(15) = 0.0001;  LB(16) = 0.001;     LB(17) = 0.0001;
    UB(15) = 0.1;     UB(16) = 1;         UB(17) = 0.1;
    
    % d1              % d2                % dd1             % dd2
    %LB(18) = 0.001;   LB(19) = 0.006524996390;     LB(20) = 1;       LB(21) = 1;
    %UB(18) = 0.09;    UB(19) = 0.006524996390;      UB(20) = 90;      UB(21) = 90;    
   LB(18) = 0.001;   LB(19) = 0.001;     LB(20) = 1;       LB(21) = 1;
   UB(18) = 0.09;    UB(19) = 0.01;      UB(20) = 90;      UB(21) = 90;
    
    % R1              % R2                % c_1               % K
   % LB(22) = 0;    LB(23) = 4.304840745572;    LB(24) = 0.000049938621;  LB(25) = 1.245409766399;
   % UB(22) = 3;    UB(23) = 4.304840745572;    UB(24) = 0.000049938621;  UB(25) = 1.245409766399;   
  LB(22) = 0;       LB(23) = 1;         LB(24) = 0.00002; LB(25) = 0.8;
  UB(22) = 2;       UB(23) = 5;         UB(24) = 0.001;  UB(25) = 1.7;
    
    % m
    LB(26) = 0.01;
    UB(26) = 0.9;
    % X10             % X20
    LB(27) = 0.009;   LB(28) = 0.00001;
    UB(27) = 0.02;    UB(28) = 0.001;
    % u                 %mu3                        % q3
    LB(29)  = 0;        LB(32) = (0.665*0.9)*0.5;   LB(33) = .01*b;
                                %= 0.001;
    UB(29)  = 0;        UB(32) = (0.665*0.9);       UB(33) = .1*b;
                                %= 0.09;
    %d3                 %dd3                % R3            %c_2
    LB(34) = 0.001;     LB(35) = 1;         LB(36) = 2;     LB(37) = 0.00001;
    UB(34) = 0.01;      UB(35) = 90;        UB(36) = 6;     UB(37) = 0.0005;
    
    %c_3                %c_4
    LB(38) = 0.00001;   LB(39) = 0.00002;
    UB(38) = 0.0005;    UB(39) = 0.001;
    
    
    Known_pat_param=[0.053971326050203   0.697532949126980   0.140829758732898   0.049823308891775   0.287075847664277   0.100002311084752...
1.372751030248839   0.900048784554349   0.025905208852193  16.397518669513957   0.246557367130911   0.160356977045714...
0.289927920071870   0.199996377898026   0.000182422835582   0.998983735943437   0.041243398348178   0.006348933736904...
0.001363483703918  17.207818562883581   1.001023586731710   0.330763814791583   3.211462268648584   0.000945227916804...
1.349543803545674   0.039506604799765   0.014499674870364   0.000504999126875                   0   0.436726084286318...
0.000852522575332   0.299751655867464   0.009525478548729   0.008866717314756  25.064958801653283   3.013995893499509...
0.000100026474657   0.000115829494806   0.000747253999344];

for test=1:1:39
    LB(test)=Known_pat_param(1,test);
    UB(test)=Known_pat_param(1,test);
end
    %}
%{
    LB(11)=0.089999971709580;
    UB(11)=0.089999971709580;
    LB(12)=0.075744808172371;
    UB(12)=0.075744808172371;
    LB(13)=0.799998358004345;
    UB(13)=0.799998358004345;
    LB(14)=0.191308373850710;
    UB(14)=0.191308373850710;
    LB(15)=0.000100038604397;
    UB(15)=0.000100038604397;
    LB(16)=0.999999630775070;
    UB(16)=0.999999630775070;
    LB(17)=0.099999996169113;
    UB(17)=0.099999996169113;
    LB(18)=0.021910550829606;
    UB(18)=0.021910550829606;
    LB(19)=0.009999949284270;
    UB(19)=0.009999949284270;
    LB(20)=1.000000380912398;
    UB(20)=1.000000380912398;
    LB(21)=1.000000853067978;
    UB(21)=1.000000853067978;
    LB(22)=2.999966302048005;
    UB(22)=2.999966302048005;
    LB(23)=5.999885075034118;
    UB(23)=5.999885075034118;
    LB(24)=0.000010091071953;
    UB(24)=0.000010091071953;
    LB(25)=1.203682865070072;
    UB(25)=1.203682865070072;
    LB(26)=0.899999661990772;
    UB(26)=0.899999661990772;
    LB(27)=0.014500064785379;
    UB(27)=0.014500064785379;
    LB(28)=0.000504999864844;
    UB(28)=0.000504999864844;
    LB(29)=0;
    UB(29)=0;
    %}
    
    x0 = 0; %collects init cond in a column vector (u1,u2)
    a0 = [androgen(1); 0; 0; 0.01; 0.0001; psa(1); 0.9*androgen(1); 0.00001 ]; %(A, u1, u2, x1, x2, P, Q,x3)
    
    %%%%%%%%%%%%%%%%%%%%%% Optimization Step %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    IC = LB; % initial parameter values
    [params,~] = fmincon(@(params)objective2(params,psa,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)...
        ,IC,[],[],[],[],LB,UB,[],options); % Finds optimized parameters
    %     [params,~] = fmincon(@(params)objective2(params,androgen,t,change,x0,a0,n,model,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data)...
    %        ,IC,[],[],[],[],LB,UB,[],options); % Finds optimized parameters
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    alphalpha4=params(5);
    alpha4f=params(6);
    alpha3f=params(7);
    alphalpha2=params(30);
    
    tint = t(1:change(n+1));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [T1_test,Y1_test] = run_model2(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    %     [T1_test,Y1_test] = run_model2(params,tint,change,x0,a0,n,model,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    result = [T1_test,Y1_test];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Save Parameter Values %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    par_store(:,i) = params; % stores parameters in a matrix to be used later for predictions and errors
    Full_model_params=params;
    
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

global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU t_b t_a timesthishasrun min_sens_rec_period timeondrug min_desns_time switch_occurence
Tdrug=[];
criticaldruglevel=0.0055;
tdrugcntr=1;
Ydrug=[];
indeces=1;
min_sens_rec_period=14;
min_desns_time=10;

for h=1:58
    switchequationtime{h} = 10000;
end
timesthishasrun=0;
startedonLEU=1;
t_b=1;  %t_a in paper
t_a=1;  %t_b in paper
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

if timesthishasrun<70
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
dDeltaL = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDeltaL*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end

%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop2(t,a,params)
global switchequationtime startedonLEU t_b t_a timeondrug
%%%%%%%%%%%%%%%%%%%% Drug Model Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta = params(1);
dDeltaC = params(2);
dDeltaL = params(3);
dBeta1 = params(4);
alpha2=params(5);
alpha4=params(6);
alpha3=params(7);
alpha1=params(30);
gamma1 = params(8);
gamma2 = params(9);
A_m = params(10);
A_d = params(31);

%%%%%%%%%%%%%%%%%%%% Tin Impact Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mu1 = params(11);   mu2 = params(12);   mu3 =params(32);
q1 = params(13);    q2 = params(14);    q3 = params(33);
b = params(15);     sigma = params(16);
epsilon = params(17);
d1 = params(18);    d2 = params(19);    d3 = params(34);
dd1 = params(20);   dd2 = params(21);   dd3 = params(35);
R1 = params(22);    R2 = params(23);    R3 = params(36);
c_1 = params(24);     K = params(25);   c_2 = params(37);
m = params(26);     c_3 = params(38);   c_4 = params(39);
u = params(29);


%separates solutions
A = a(1); u1 = a(2); u2 = a(3); x1 = a(4); x2 = a(5); P = a(6); Q = a(7); x3=a(8);
%%%%%%%%%%%%%%%%%%%  Shortcuts %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Drug Model
% Drug 1 Effectiveness
f1 = 1/(1 + (u1/dBeta1));
%%%%%% Tin Impact model
% Droop Equation Growth Rate
if q1>Q
    ux1 = 0;
else
    ux1 = mu1*(1 - (abs(q1)/Q));
end
if q2 > Q
    ux2 = 0;
else
    ux2 = mu2*(1 - (abs(q2)/Q));
end
if q3 > Q
    ux3 = 0;
else
    ux3 = mu3*(1 - (abs(q3)/Q));
end
% Death rate dues to intracellular androgen
Dx1 = d1*R1/(Q+R1);    Dx2 = d2*R2/(Q+R2); Dx3 = d3*R3/(Q+R3);
% Cell transformation
lambda_1 = c_1*K/(Q + K);
lambda_2 = c_2*K/(Q + K);
lambda_3 = c_3*K/(Q + K);
lambda_4 = c_4*K/(Q + K);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points

if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(alpha1*t+1)).^(-t.*alpha2))-((1/(1+exp(30*t))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t; 
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{1})))));
        t_b=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(alpha1*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{2})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 2:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{3})))));
        t_b=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(alpha1*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{4})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 4:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{5})))));
        t_b=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(alpha1*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{6})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 6:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{7})))));
        t_b=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(alpha1*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{8})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 8:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{9})))));
        t_b=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(alpha1*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{10})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 10:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{11})))));
        t_b=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(alpha1*(t-switchequationtime{12})+t_b)).^(-(t-switchequationtime{12}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{12})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 12:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{13})))));
        t_b=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(alpha1*(t-switchequationtime{14})+t_b)).^(-(t-switchequationtime{14}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{14})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 14:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{15})))));
        t_b=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(alpha1*(t-switchequationtime{16})+t_b)).^(-(t-switchequationtime{16}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{16})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 16:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{17})))));
        t_b=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(alpha1*(t-switchequationtime{18})+t_b)).^(-(t-switchequationtime{18}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{18})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 18:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{19})))));
        t_b=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(alpha1*(t-switchequationtime{20})+t_b)).^(-(t-switchequationtime{20}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{20})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 20:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{21})))));
        t_b=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(alpha1*(t-switchequationtime{22})+t_b)).^(-(t-switchequationtime{22}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{22})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 22:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{23})))));
        t_b=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(alpha1*(t-switchequationtime{24})+t_b)).^(-(t-switchequationtime{24}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{24})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 24:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{25})))));
        t_b=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(alpha1*(t-switchequationtime{26})+t_b)).^(-(t-switchequationtime{26}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{26})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 26:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{27})))));
        t_b=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(alpha1*(t-switchequationtime{28})+t_b)).^(-(t-switchequationtime{28}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{28})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 28:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{29})))));
        t_b=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(alpha1*(t-switchequationtime{30})+t_b)).^(-(t-switchequationtime{30}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{30})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 30:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{31}&& t<=switchequationtime{32}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{31}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{31})))));
        t_b=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(log(alpha1*(t-switchequationtime{32})+t_b)).^(-(t-switchequationtime{32}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{32})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 32:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{33}&& t<=switchequationtime{34}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{33}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{33})))));
        t_b=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(log(alpha1*(t-switchequationtime{34})+t_b)).^(-(t-switchequationtime{34}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{34})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 34:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{35}&& t<=switchequationtime{36}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{35}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{35})))));
        t_b=f2;
    elseif t>switchequationtime{36} && t<=switchequationtime{37}
        f2=(log(alpha1*(t-switchequationtime{36})+t_b)).^(-(t-switchequationtime{36}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{36})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 36:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{37}&& t<=switchequationtime{38}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{37}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{37})))));
        t_b=f2;
    elseif t>switchequationtime{38} && t<=switchequationtime{39}
        f2=(log(alpha1*(t-switchequationtime{38})+t_b)).^(-(t-switchequationtime{38}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{38})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 38:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{39}&& t<=switchequationtime{40}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{39}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{39})))));
        t_b=f2;
    elseif t>switchequationtime{40} && t<=switchequationtime{41}
        f2=(log(alpha1*(t-switchequationtime{40})+t_b)).^(-(t-switchequationtime{40}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{40})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 40:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{41}&& t<=switchequationtime{42}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{41}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{41})))));
        t_b=f2;
    elseif t>switchequationtime{42} && t<=switchequationtime{43}
        f2=(log(alpha1*(t-switchequationtime{42})+t_b)).^(-(t-switchequationtime{42}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{42})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 42:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{43}&& t<=switchequationtime{44}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{43}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{43})))));
        t_b=f2;
    elseif t>switchequationtime{44} && t<=switchequationtime{45}
        f2=(log(alpha1*(t-switchequationtime{44})+t_b)).^(-(t-switchequationtime{44}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{44})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 44:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{45}&& t<=switchequationtime{46}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{45}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{45})))));
        t_b=f2;
    elseif t>switchequationtime{46} && t<=switchequationtime{47}
        f2=(log(alpha1*(t-switchequationtime{46})+t_b)).^(-(t-switchequationtime{46}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{46})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 46:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{47}&& t<=switchequationtime{48}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{47}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{47})))));
        t_b=f2;
    elseif t>switchequationtime{48} && t<=switchequationtime{49}
        f2=(log(alpha1*(t-switchequationtime{48})+t_b)).^(-(t-switchequationtime{48}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{48})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 48:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{49}&& t<=switchequationtime{50}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{49}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{49})))));
        t_b=f2;
    elseif t>switchequationtime{50} && t<=switchequationtime{51}
        f2=(log(alpha1*(t-switchequationtime{50})+t_b)).^(-(t-switchequationtime{50}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{50})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 50:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{51}&& t<=switchequationtime{52}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{51}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{51})))));
        t_b=f2;
    elseif t>switchequationtime{52} && t<=switchequationtime{53}
        f2=(log(alpha1*(t-switchequationtime{52})+t_b)).^(-(t-switchequationtime{52}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{52})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 52:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{53}&& t<=switchequationtime{54}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{53}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{53})))));
        t_b=f2;
    elseif t>switchequationtime{54} && t<=switchequationtime{55}
        f2=(log(alpha1*(t-switchequationtime{54})+t_b)).^(-(t-switchequationtime{54}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{54})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 54:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{55}&& t<=switchequationtime{56}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{55}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{55})))));
        t_b=f2;
    elseif t>switchequationtime{56} && t<=switchequationtime{57}
        f2=(log(alpha1*(t-switchequationtime{56})+t_b)).^(-(t-switchequationtime{56}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{56})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 56:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{57}&& floor(t)<=switchequationtime{58}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{57}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{57})))));
        t_b=f2;
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t)))));
        t_b=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(alpha1*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t-switchequationtime{1};
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        t_b=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(alpha1*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 3:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        t_b=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(alpha1*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 5:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        t_b=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(alpha1*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 7:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        t_b=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(alpha1*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 9:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        t_b=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(alpha1*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 11:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        t_b=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(alpha1*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 13:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        t_b=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(alpha1*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 15:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        t_b=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(alpha1*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 17:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        t_b=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(alpha1*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 19:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        t_b=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(alpha1*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 21:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        t_b=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(alpha1*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 23:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        t_b=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(alpha1*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 25:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        t_b=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(alpha1*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 27:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        t_b=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(alpha1*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 29:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        t_b=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(alpha1*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 31:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        t_b=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(alpha1*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 33:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        t_b=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(alpha1*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 35:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    end
end
A_2=A_m*exp(-A_d*timeondrug);
%A_2=-A_d*timeondrug+A_m;
F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dA = gamma2 + gamma1*(1 - A/A_2)*F - dDelta*A;
du1 = - dDeltaC*u1;
du2 = - dDeltaL*u2;
dx1 = ux1*x1 - Dx1*x1 - dd1*x1*x1 - lambda_1*x1+lambda_2+x2;
dx2 = ux2*x2 - Dx2*x2 - dd2*x2*x2 + lambda_1*x1-lambda_2*x2-lambda_3*x2+lambda_4*x3;
dx3 = ux3*x3 - Dx3*x3 - dd3*x3*x3 + lambda_3*x2-lambda_4*x3;
dP  = b*Q + sigma*Q*(x1+x2+x3) - epsilon*P;
dQ  = m*(A-Q) - (ux1*Q*x1 + ux2*Q*x2+ ux3*Q*x3)/(x1+x2+x3);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
da = [dA; du1; du2; dx1; dx2; dP; dQ; dx3];

end

%% Find indeces
function [t_data_indices, t_indices] = indices_finder2(t_data,t)
[~,t_indices] = intersect(t,t_data,'stable');
[~,t_data_indices] = intersect(t_data,t,'stable');
% [~,t_data_indices] = intersect(t_data,t(t_indices),'stable');
end










































































































%% Forecasting












































































function [out] =  forecasting_model_1
global Full_model_params ANDROGEN_params criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU t_b timesthishasrun t_a error_method weight change_androgen Whenfittingstopped LIST min_sens_rec_period switch_occurence timeondrug
switch_occurence=0;
timeondrug=0;
%{
    This function uses all the solved parameters for PSA and Androgen to
    forecast a set period. Also the error if is found, assuming that the
    forecasting period has data when validating the model.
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
nParams = 39;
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
    %     t_b=1;  %t_a in paper
    %     t_a=0;  %t_b in paper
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
    
    for j=1:1:39
        params(j)=Full_model_params(j);
    end
    Full_model_params
    x10 = params(27);
    x20 = params(28);
    x30 = params(28);
    
    x0 = 0; %collects init cond in a column vector (u1,u2)
    a0 = [androgen(1); 0; 0; x10; x20; psa(1); 0.9*androgen(1); 0.00001 ]; %(A, u1, u2, x1, x2, x3, P, Q)
    format long
    Full_model_params
    patientpar = strcat('patientparams_th_',num2str(LIST),'.mat');
    save(patientpar,'Full_model_params')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    alphalpha4=params(5);
    alpha4f=params(6);
    alpha3f=params(7);
    alphalpha2=params(30);
    
    tint = t(1:change(n+1));
    %     [T1_test,Y1_test] = run_model3(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection);
    
    [T1_test,Y1_test] = run_model3(params,tint,change,x0,a0,n,model,psa,androgen,monthly_injection,t_CPA_data,t_LEU_data,CPA_inj_data,LEU_inj_data);
    result = [T1_test,Y1_test];
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Plotting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    patientd = strcat('p',num2str(LIST));
    
    figure
    plot(T1_test,Y1_test(:,1),'b','LineWidth',2);
    hold on;
    scatter(t(1:change(n+1)),androgen(1:change(n+1)),'k','LineWidth',3)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    title(strcat('Androgen Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',26);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Androgen (nmol/L)','FontSize',26);
    legend('New Androgen Model','Data','FontSize',13);
    box on;
    hold off;
    savefig(strcat(patientd,'_3pop_mdl_androgen.fig'))
    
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
    savefig(strcat(patientd,'_3pop_mdl_zoomedDrugAmount.fig'))
       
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
    savefig(strcat(patientd,'_3pop_mdl_DrugAmount.fig'))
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
                f2array=[f2array;((log(alphalpha2*T1_test(t1cntr,1)+1)).^(-T1_test(t1cntr,1).*alphalpha4))-((1/(1+exp(20*T1_test(t1cntr,1)))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{1} && T1_test(t1cntr,1)<=switchequationtime{2}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{1}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{1}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{2} && T1_test(t1cntr,1)<=switchequationtime{3}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{2})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{2}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{2})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{3} && T1_test(t1cntr,1)<=switchequationtime{4}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{3}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{3}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{4} && T1_test(t1cntr,1)<=switchequationtime{5}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{4})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{4}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{4})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{5} && T1_test(t1cntr,1)<=switchequationtime{6}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{5}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{5}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{6} && T1_test(t1cntr,1)<=switchequationtime{7}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{6})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{6}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{6})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{7}&& T1_test(t1cntr,1)<=switchequationtime{8}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{7}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{7}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{8} && T1_test(t1cntr,1)<=switchequationtime{9}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{8})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{8}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{8})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{9} && T1_test(t1cntr,1)<=switchequationtime{10}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{9}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{9}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{10} && T1_test(t1cntr,1)<=switchequationtime{11}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{10})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{10}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{10})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{11}&& T1_test(t1cntr,1)<=switchequationtime{12}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{11}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{11}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{12} && T1_test(t1cntr,1)<=switchequationtime{13}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{12})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{12}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{12})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{13}&& T1_test(t1cntr,1)<=switchequationtime{14}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{13}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{13}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{14} && T1_test(t1cntr,1)<=switchequationtime{15}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{14})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{14}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{14})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{15} && T1_test(t1cntr,1)<=switchequationtime{16}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{15}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{15}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{16} && T1_test(t1cntr,1)<=switchequationtime{17}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{16})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{16}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{16})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{17}&& T1_test(t1cntr,1)<=switchequationtime{18}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{17}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{17}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{18} && T1_test(t1cntr,1)<=switchequationtime{19}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{18})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{18}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{18})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{19}&& T1_test(t1cntr,1)<=switchequationtime{20}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{19}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{19}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{20} && T1_test(t1cntr,1)<=switchequationtime{21}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{20})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{20}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{20})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{21}&& T1_test(t1cntr,1)<=switchequationtime{22}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{21}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{21}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{22} && T1_test(t1cntr,1)<=switchequationtime{23}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{22})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{22}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{22})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{23}&& T1_test(t1cntr,1)<=switchequationtime{24}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{23}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{23}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{24} && T1_test(t1cntr,1)<=switchequationtime{25}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{24})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{24}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{24})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{25} && T1_test(t1cntr,1)<=switchequationtime{26}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{25}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{25}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{26} && T1_test(t1cntr,1)<=switchequationtime{27}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{26})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{26}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{26})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{27}&& T1_test(t1cntr,1)<=switchequationtime{28}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{27}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{27}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{28} && T1_test(t1cntr,1)<=switchequationtime{29}
                f2array=[f2array;((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{28})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{28}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{28})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{29}&& T1_test(t1cntr,1)<=switchequationtime{30}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{29}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{29}))))))];
                t_b=f2array(end,1);
            end
            
            
        elseif startedonLEU==0
            
            if T1_test(t1cntr,1)<=switchequationtime{1}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{1} && T1_test(t1cntr,1)<=switchequationtime{2}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{1})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{1}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{1})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{2} && T1_test(t1cntr,1)<=switchequationtime{3}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{2}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{2}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{3} && T1_test(t1cntr,1)<=switchequationtime{4}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{3})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{3}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{3})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{4} && T1_test(t1cntr,1)<=switchequationtime{5}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{4}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{4}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{5} && T1_test(t1cntr,1)<=switchequationtime{6}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{5})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{5}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{5})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{6} && T1_test(t1cntr,1)<=switchequationtime{7}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{6}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{6}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{7} && T1_test(t1cntr,1)<=switchequationtime{8}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{7})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{7}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{7})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{8} && T1_test(t1cntr,1)<=switchequationtime{9}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{8}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{8}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{9} && T1_test(t1cntr,1)<=switchequationtime{10}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{9})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{9}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{9})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{10} && T1_test(t1cntr,1)<=switchequationtime{11}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{10}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{10}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{11} && T1_test(t1cntr,1)<=switchequationtime{12}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{11})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{11}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{11})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{12} && T1_test(t1cntr,1)<=switchequationtime{13}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{12}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{12}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{13} && T1_test(t1cntr,1)<=switchequationtime{14}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{13})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{13}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{13})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{14} && T1_test(t1cntr,1)<=switchequationtime{15}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{14}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{14}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{15} && T1_test(t1cntr,1)<=switchequationtime{16}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{15})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{15}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{15})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{16} && T1_test(t1cntr,1)<=switchequationtime{17}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{16}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{16}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{17} && T1_test(t1cntr,1)<=switchequationtime{18}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{17})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{17}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{17})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{18} && T1_test(t1cntr,1)<=switchequationtime{19}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{18}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{18}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{19} && T1_test(t1cntr,1)<=switchequationtime{20}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{19})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{19}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{19})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{20} && T1_test(t1cntr,1)<=switchequationtime{21}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{20}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{20}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{21} && T1_test(t1cntr,1)<=switchequationtime{22}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{21})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{21}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{21})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{22} && T1_test(t1cntr,1)<=switchequationtime{23}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{22}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{22}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{23} && T1_test(t1cntr,1)<=switchequationtime{24}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{23})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{23}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{23})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{24} && T1_test(t1cntr,1)<=switchequationtime{25}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{24}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{24}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{25} && T1_test(t1cntr,1)<=switchequationtime{26}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{25})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{25}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{25})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{26} && T1_test(t1cntr,1)<=switchequationtime{27}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{26}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{26}))))))];
                t_b=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{27} && T1_test(t1cntr,1)<=switchequationtime{28}
                f2array=[f2array; ((log(alphalpha2*(T1_test(t1cntr,1)-switchequationtime{27})+1)).^(-(T1_test(t1cntr,1)-switchequationtime{27}).*alphalpha4))-((1/(1+exp(30*(T1_test(t1cntr,1)-switchequationtime{27})))).*((1-t_b)/.5))];
                t_a=f2array(end,1);
            elseif T1_test(t1cntr,1)>switchequationtime{28} && T1_test(t1cntr,1)<=switchequationtime{29}
                f2array=[f2array;((1./(1+(Y1_test(t1cntr,3)+1).*10^(alpha3f).*exp(-alpha4f.*(T1_test(t1cntr,1)-switchequationtime{28}))))-(((1/(1+(1+Y1_test(t1cntr,3)).*10^(alpha3f)))-t_a)/(0.5.*(1+exp(30.*(T1_test(t1cntr,1)-switchequationtime{28}))))))];
                t_b=f2array(end,1);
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
    ylabel('Drug Effect on Testes Androgen (model units)','FontSize',16);
    box on;
    title(strcat('Drug Effect on Testes Androgen Fit/Forecast for Patient ',num2str(LIST)),'FontSize',24);
    legend('f_C (CPA Effect)','f_L (LEU Effect)','F (overall drug effect)','FontSize',13)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    hold off;
    
    savefig(strcat(patientd,'_3pop_mdl_DrugEffect.fig'))
    
    figure
    plot(T1_test,Y1_test(:,6),'b','LineWidth',2);
    hold on;
    scatter(t(1:change(n+1)),psa(1:change(n+1)),'k','LineWidth',3)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    title(strcat('PSA Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',26);
    xlabel('Time (Days)','FontSize',26);
    ylabel('PSA (\mug/L)','FontSize',26);
    legend('New PSA Model','Data','FontSize',13);
    box on;
    hold off;
    savefig(strcat(patientd,'_3pop_mdl_PSA.fig'))
    
    intracellur_androgen_max=max(Y1_test(:,7))
    
    figure
    plot(T1_test,Y1_test(:,4),'k','LineWidth',5);
    hold on;
    plot(T1_test,Y1_test(:,5),'r','LineWidth',3);
    plot(T1_test,Y1_test(:,8),'g','LineWidth',3);
    %scatter(t(1:change(n+1)),psa(1:change(n+1)),'k','LineWidth',3)
    line([Whenfittingstopped Whenfittingstopped],ylim,'linewidth',2,'Color', [0.5 0.5 0.5]);
    %line([287 287],ylim,'linewidth',1,'Color', [0 0 0]);
    %line([476 476],ylim,'linewidth',1,'Color', [0 0 0]);
    %line([735 735],ylim,'linewidth',1,'Color', [0 0 0]);
    %line([931 931],ylim,'linewidth',1,'Color', [0 0 0]);
    title(strcat('Cancer Cell Populations Fitting/Forecasting for Patient ',num2str(LIST)),'FontSize',22);
    xlabel('Time (Days)','FontSize',26);
    ylabel('Volume of Populations (L)','FontSize',26);
    legend('Androgen Dependent Cell Pop.','Androgen Producing Cell Pop.','Androgen Independent Cell Pop.','FontSize',10);
    box on;
    hold off;
    savefig(strcat(patientd,'_3pop_mdl_CellPop.fig'))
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
global criticaldruglevel Tdrug tdrugcntr Ydrug switchequationtime indeces startedonLEU t_b t_a timesthishasrun options Whenfittingstopped min_sens_rec_period switch_occurence min_desns_time
Tdrug=[];
criticaldruglevel=0.0055;
tdrugcntr=1;
Ydrug=[];
indeces=1;
min_sens_rec_period=14;
min_desns_time=10;

for h=1:58
    switchequationtime{h} = 10000;
end
timesthishasrun=0;
startedonLEU=1;
t_b=1;  %t_a in paper
t_a=1;  %t_b in paper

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

if timesthishasrun<70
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
                if timesthishasrun<70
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
                            elseif (Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) %|| (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel)) 
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)<switchequationtime{indeces-1}+min_desns_time||Tdrug(tdrugcntr,1)>switchequationtime{indeces-1}+min_sens_rec_period+min_desns_time)
                                    %&& (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time)&& switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                          
                            end
                            
                        elseif Ydrug(tdrugcntr,1)<criticaldruglevel
                            if  Tdrug(tdrugcntr,1)==1
                                %disp('started off LEU drug')
                                startedonLEU=0;
                            elseif  (Ydrug(tdrugcntr,1)<criticaldruglevel && Ydrug(tdrugcntr-1,1)>=criticaldruglevel) %((Ydrug(tdrugcntr,1)>=criticaldruglevel && Ydrug(tdrugcntr-1,1)<criticaldruglevel) ||
                                switch_occurence=1; %lets it be known a switch should could occur if <min_dens_time or >min_dens_time+min_sens_rec_period
                                %temp_switch_time_storage=Tdrug(tdrugcntr,1);
                                if switchequationtime{1}==10000
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                elseif Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    %Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time %|| Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time) %% add in minumum time between switch
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                end
                                
                            elseif indeces>1
                               if Tdrug(tdrugcntr,1)>switchequationtime{indeces-1} && (Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}>=min_sens_rec_period+min_desns_time || Tdrug(tdrugcntr,1)-switchequationtime{indeces-1}<min_desns_time) && switch_occurence==1
                                    switchequationtime{indeces}=Tdrug(tdrugcntr,1);
                                    indeces=indeces+1;
                                    switch_occurence=0;
                                    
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
dDeltaL = params(3); %0.06;%p(21);
%separates solutions
u2= x(1);
%%%%%%%%%%%%%%%%%%%  Parameters for ODE System %%%%%%%%%%%%%%%%%%%%%%%%
du2 = - dDeltaL*u2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dx = du2;
end


%% Androgen functions (for right now not including u2 value in function)
function da = newTwo_pop3(t,a,params)
global switchequationtime startedonLEU t_b t_a timeondrug
%%%%%%%%%%%%%%%%%%%% Drug Model Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dDelta = params(1);
dDeltaC = params(2);
dDeltaL = params(3);
dBeta1 = params(4);
alpha1=params(30);
alpha2=params(5);
alpha4=params(6);
alpha3=params(7);
gamma1 = params(8);
gamma2 = params(9);
A_m = params(10);
A_d = params(31);

%%%%%%%%%%%%%%%%%%%% Tin Impact Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mu1 = params(11);   mu2 = params(12);   mu3 =params(32);
q1 = params(13);    q2 = params(14);    q3 = params(33);
b = params(15);     sigma = params(16);
epsilon = params(17);
d1 = params(18);    d2 = params(19);    d3 = params(34);
dd1 = params(20);   dd2 = params(21);   dd3 = params(35);
R1 = params(22);    R2 = params(23);    R3 = params(36);
c_1 = params(24);     K = params(25);   c_2 = params(37);
m = params(26);     c_3 = params(38);   c_4 = params(39);
u = params(29);

%separates solutions
A = a(1); u1 = a(2); u2 = a(3); x1 = a(4); x2 = a(5); P = a(6); Q = a(7); x3=a(8);
%%%%%%%%%%%%%%%%%%%  Shortcuts %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Drug Model
% Drug 1 Effectiveness
f1 = 1/(1 + (u1/dBeta1));
%%%%%% Tin Impact model
% Droop Equation Growth Rate
if q1>Q
    ux1 = 0;
else
    ux1 = mu1*(1 - (abs(q1)/Q));
end
if q2 > Q
    ux2 = 0;
else
    ux2 = mu2*(1 - (abs(q2)/Q));
end
if q3 > Q
    ux3 = 0;
else
    ux3 = mu3*(1 - (abs(q3)/Q));
end
% Death rate dues to intracellular androgen
Dx1 = d1*R1/(Q+R1);    Dx2 = d2*R2/(Q+R2); Dx3 = d3*R3/(Q+R3);
% Cell transformation
lambda_1 = c_1*K/(Q + K);
lambda_2 = c_2*K/(Q + K);
lambda_3 = c_3*K/(Q + K);
lambda_4 = c_4*K/(Q + K);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Below code, seperates out t values to appropriate f2 equation based on
%the previosly determined switching points


if startedonLEU==1
    if t<=switchequationtime{1}
        f2=((log(alpha1*t+1)).^(-t.*alpha2))-((1/(1+exp(30*t))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t; 
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{1}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{1})))));
        t_b=f2;
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=((log(alpha1*(t-switchequationtime{2})+1)).^(-(t-switchequationtime{2}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{2})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 2:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods; 
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{3}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{3})))));
        t_b=f2;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=((log(alpha1*(t-switchequationtime{4})+1)).^(-(t-switchequationtime{4}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{4})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 4:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{5}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{5})))));
        t_b=f2;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=((log(alpha1*(t-switchequationtime{6})+1)).^(-(t-switchequationtime{6}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{6})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 6:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{7}&& t<=switchequationtime{8}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{7}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{7})))));
        t_b=f2;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=((log(alpha1*(t-switchequationtime{8})+1)).^(-(t-switchequationtime{8}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{8})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 8:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{9}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{9})))));
        t_b=f2;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(log(alpha1*(t-switchequationtime{10})+1)).^(-(t-switchequationtime{10}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{10})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 10:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{11}&& t<=switchequationtime{12}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{11}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{11})))));
        t_b=f2;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(log(alpha1*(t-switchequationtime{12})+t_b)).^(-(t-switchequationtime{12}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{12})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 12:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{13}&& t<=switchequationtime{14}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{13}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{13})))));
        t_b=f2;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(log(alpha1*(t-switchequationtime{14})+t_b)).^(-(t-switchequationtime{14}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{14})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 14:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{15}&& t<=switchequationtime{16}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{15}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{15})))));
        t_b=f2;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(log(alpha1*(t-switchequationtime{16})+t_b)).^(-(t-switchequationtime{16}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{16})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 16:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{17}&& t<=switchequationtime{18}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{17}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{17})))));
        t_b=f2;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(log(alpha1*(t-switchequationtime{18})+t_b)).^(-(t-switchequationtime{18}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{18})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 18:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{19}&& t<=switchequationtime{20}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{19}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{19})))));
        t_b=f2;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(log(alpha1*(t-switchequationtime{20})+t_b)).^(-(t-switchequationtime{20}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{20})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 20:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{21}&& t<=switchequationtime{22}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{21}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{21})))));
        t_b=f2;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(log(alpha1*(t-switchequationtime{22})+t_b)).^(-(t-switchequationtime{22}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{22})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 22:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{23}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{23})))));
        t_b=f2;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(log(alpha1*(t-switchequationtime{24})+t_b)).^(-(t-switchequationtime{24}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{24})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 24:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{25}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{25})))));
        t_b=f2;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(log(alpha1*(t-switchequationtime{26})+t_b)).^(-(t-switchequationtime{26}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{26})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 26:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{27}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{27})))));
        t_b=f2;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(log(alpha1*(t-switchequationtime{28})+t_b)).^(-(t-switchequationtime{28}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{28})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 28:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{29}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{29})))));
        t_b=f2;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(log(alpha1*(t-switchequationtime{30})+t_b)).^(-(t-switchequationtime{30}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{30})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 30:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{31}&& t<=switchequationtime{32}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{31}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{31})))));
        t_b=f2;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(log(alpha1*(t-switchequationtime{32})+t_b)).^(-(t-switchequationtime{32}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{32})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 32:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{33}&& t<=switchequationtime{34}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{33}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{33})))));
        t_b=f2;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(log(alpha1*(t-switchequationtime{34})+t_b)).^(-(t-switchequationtime{34}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{34})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 34:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{35}&& t<=switchequationtime{36}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{35}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{35})))));
        t_b=f2;
    elseif t>switchequationtime{36} && t<=switchequationtime{37}
        f2=(log(alpha1*(t-switchequationtime{36})+t_b)).^(-(t-switchequationtime{36}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{36})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 36:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{37}&& t<=switchequationtime{38}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{37}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{37})))));
        t_b=f2;
    elseif t>switchequationtime{38} && t<=switchequationtime{39}
        f2=(log(alpha1*(t-switchequationtime{38})+t_b)).^(-(t-switchequationtime{38}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{38})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 38:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{39}&& t<=switchequationtime{40}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{39}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{39})))));
        t_b=f2;
    elseif t>switchequationtime{40} && t<=switchequationtime{41}
        f2=(log(alpha1*(t-switchequationtime{40})+t_b)).^(-(t-switchequationtime{40}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{40})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 40:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{41}&& t<=switchequationtime{42}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{41}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{41})))));
        t_b=f2;
    elseif t>switchequationtime{42} && t<=switchequationtime{43}
        f2=(log(alpha1*(t-switchequationtime{42})+t_b)).^(-(t-switchequationtime{42}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{42})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 42:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{43}&& t<=switchequationtime{44}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{43}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{43})))));
        t_b=f2;
    elseif t>switchequationtime{44} && t<=switchequationtime{45}
        f2=(log(alpha1*(t-switchequationtime{44})+t_b)).^(-(t-switchequationtime{44}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{44})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 44:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{45}&& t<=switchequationtime{46}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{45}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{45})))));
        t_b=f2;
    elseif t>switchequationtime{46} && t<=switchequationtime{47}
        f2=(log(alpha1*(t-switchequationtime{46})+t_b)).^(-(t-switchequationtime{46}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{46})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 46:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{47}&& t<=switchequationtime{48}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{47}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{47})))));
        t_b=f2;
    elseif t>switchequationtime{48} && t<=switchequationtime{49}
        f2=(log(alpha1*(t-switchequationtime{48})+t_b)).^(-(t-switchequationtime{48}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{48})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 48:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{49}&& t<=switchequationtime{50}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{49}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{49})))));
        t_b=f2;
    elseif t>switchequationtime{50} && t<=switchequationtime{51}
        f2=(log(alpha1*(t-switchequationtime{50})+t_b)).^(-(t-switchequationtime{50}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{50})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 50:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{51}&& t<=switchequationtime{52}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{51}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{51})))));
        t_b=f2;
    elseif t>switchequationtime{52} && t<=switchequationtime{53}
        f2=(log(alpha1*(t-switchequationtime{52})+t_b)).^(-(t-switchequationtime{52}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{52})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 52:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{53}&& t<=switchequationtime{54}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{53}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{53})))));
        t_b=f2;
    elseif t>switchequationtime{54} && t<=switchequationtime{55}
        f2=(log(alpha1*(t-switchequationtime{54})+t_b)).^(-(t-switchequationtime{54}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{54})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 54:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{55}&& t<=switchequationtime{56}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{55}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{55})))));
        t_b=f2;
    elseif t>switchequationtime{56} && t<=switchequationtime{57}
        f2=(log(alpha1*(t-switchequationtime{56})+t_b)).^(-(t-switchequationtime{56}).*alpha2)-((1/(1+exp(30*(t-switchequationtime{56})))).*((1-t_b)/.5));
        t_a=f2;
        tods=0;
            for tcdown = 56:-2:2
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{57}&& floor(t)<=switchequationtime{58}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{57}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{57})))));
        t_b=f2;
    end
    
    
elseif startedonLEU==0
    %disp('did not start on drug')
    if t<=switchequationtime{1}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t)))));
        t_b=f2;
    elseif t>switchequationtime{1} && t<=switchequationtime{2}
        f2=((log(alpha1*(t-switchequationtime{1})+1)).^(-(t-switchequationtime{1}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{1})))).*((1-t_b)/.5));
        t_a=f2;
        timeondrug=t-switchequationtime{1};
    elseif t>switchequationtime{2} && t<=switchequationtime{3}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{2}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{2})))));
        t_b=f2;
    elseif t>switchequationtime{3} && t<=switchequationtime{4}
        f2=((log(alpha1*(t-switchequationtime{3})+1)).^(-(t-switchequationtime{3}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{3})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 3:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{4} && t<=switchequationtime{5}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{4}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{4})))));
        t_b=f2;
    elseif t>switchequationtime{5} && t<=switchequationtime{6}
        f2=((log(alpha1*(t-switchequationtime{5})+1)).^(-(t-switchequationtime{5}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{5})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 5:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{6} && t<=switchequationtime{7}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{6}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{6})))));
        t_b=f2;
    elseif t>switchequationtime{7} && t<=switchequationtime{8}
        f2=((log(alpha1*(t-switchequationtime{7})+1)).^(-(t-switchequationtime{7}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{7})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 7:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{8} && t<=switchequationtime{9}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{8}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{8})))));
        t_b=f2;
    elseif t>switchequationtime{9} && t<=switchequationtime{10}
        f2=((log(alpha1*(t-switchequationtime{9})+1)).^(-(t-switchequationtime{9}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{9})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 9:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{10} && t<=switchequationtime{11}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{10})))));
        t_b=f2;
    elseif t>switchequationtime{11} && t<=switchequationtime{12}
        f2=((log(alpha1*(t-switchequationtime{11})+1)).^(-(t-switchequationtime{11}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{11})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 11:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{12} && t<=switchequationtime{13}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{12}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{12})))));
        t_b=f2;
    elseif t>switchequationtime{13} && t<=switchequationtime{14}
        f2=((log(alpha1*(t-switchequationtime{13})+1)).^(-(t-switchequationtime{13}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{13})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 13:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{14} && t<=switchequationtime{15}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{14}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{14})))));
        t_b=f2;
    elseif t>switchequationtime{15} && t<=switchequationtime{16}
        f2=((log(alpha1*(t-switchequationtime{15})+1)).^(-(t-switchequationtime{15}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{15})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 15:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{16} && t<=switchequationtime{17}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{16}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{16})))));
        t_b=f2;
    elseif t>switchequationtime{17} && t<=switchequationtime{18}
        f2=((log(alpha1*(t-switchequationtime{17})+1)).^(-(t-switchequationtime{17}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{17})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 17:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{18} && t<=switchequationtime{19}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{18}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{18})))));
        t_b=f2;
    elseif t>switchequationtime{19} && t<=switchequationtime{20}
        f2=((log(alpha1*(t-switchequationtime{19})+1)).^(-(t-switchequationtime{19}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{19})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 19:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{20} && t<=switchequationtime{21}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{20}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{20})))));
        t_b=f2;
    elseif t>switchequationtime{21} && t<=switchequationtime{22}
        f2=((log(alpha1*(t-switchequationtime{21})+1)).^(-(t-switchequationtime{21}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{21})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 21:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{22} && t<=switchequationtime{23}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{22}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{22})))));
        t_b=f2;
    elseif t>switchequationtime{23} && t<=switchequationtime{24}
        f2=((log(alpha1*(t-switchequationtime{23})+1)).^(-(t-switchequationtime{23}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{23})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 23:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{24} && t<=switchequationtime{25}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{24}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{24})))));
        t_b=f2;
    elseif t>switchequationtime{25} && t<=switchequationtime{26}
        f2=((log(alpha1*(t-switchequationtime{25})+1)).^(-(t-switchequationtime{25}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{25})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 25:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{26} && t<=switchequationtime{27}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{26}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{26})))));
        t_b=f2;
    elseif t>switchequationtime{27} && t<=switchequationtime{28}
        f2=((log(alpha1*(t-switchequationtime{27})+1)).^(-(t-switchequationtime{27}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{27})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 27:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{28} && t<=switchequationtime{29}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{28}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{28})))));
        t_b=f2;
    elseif t>switchequationtime{29} && t<=switchequationtime{30}
        f2=((log(alpha1*(t-switchequationtime{29})+1)).^(-(t-switchequationtime{29}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{29})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 29:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{30} && t<=switchequationtime{31}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{30}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{30})))));
        t_b=f2;
    elseif t>switchequationtime{31} && t<=switchequationtime{32}
        f2=((log(alpha1*(t-switchequationtime{31})+1)).^(-(t-switchequationtime{31}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{31})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 31:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{32} && t<=switchequationtime{33}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{32}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{32})))));
        t_b=f2;
    elseif t>switchequationtime{33} && t<=switchequationtime{34}
        f2=((log(alpha1*(t-switchequationtime{33})+1)).^(-(t-switchequationtime{33}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{33})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 33:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    elseif t>switchequationtime{34} && t<=switchequationtime{35}
        f2=(1./(1+(u2+1).*10^(alpha3).*exp(-alpha4.*(t-switchequationtime{34}))))-(((1/(1+(1+u2).*10^(alpha3)))-t_a)/(0.5.*(1+exp(30.*(t-switchequationtime{34})))));
        t_b=f2;
    elseif t>switchequationtime{35} && t<=switchequationtime{36}
        f2=((log(alpha1*(t-switchequationtime{35})+1)).^(-(t-switchequationtime{35}).*alpha2))-((1/(1+exp(30*(t-switchequationtime{35})))).*((1-t_b)/.5));
        t_a=f2;
        tods=switchequationtime{1};
            for tcdown = 35:-2:3
            tods=tods+(switchequationtime{tcdown}-switchequationtime{tcdown-1});
            end
        timeondrug=t-tods;
    end
end
A_2=A_m*exp(-A_d*timeondrug);
%A_2=-A_d*timeondrug+A_m;
F = f1*f2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dA = gamma2 + gamma1*(1 - A/A_2)*F - dDelta*A;
du1 = - dDeltaC*u1;
du2 = - dDeltaL*u2;
dx1 = ux1*x1 - Dx1*x1 - dd1*x1*x1 - lambda_1*x1+lambda_2+x2;
dx2 = ux2*x2 - Dx2*x2 - dd2*x2*x2 + lambda_1*x1-lambda_2*x2-lambda_3*x2+lambda_4*x3;
dx3 = ux3*x3 - Dx3*x3 - dd3*x3*x3 + lambda_3*x2-lambda_4*x3;
dP  = b*Q + sigma*Q*(x1+x2+x3) - epsilon*P;
dQ  = m*(A-Q) - (ux1*Q*x1 + ux2*Q*x2+ ux3*Q*x3)/(x1+x2+x3);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
da = [dA; du1; du2; dx1; dx2; dP; dQ; dx3];

end

%% Find indeces
function [t_data_indices, t_indices] = indices_finder3(t_data,t)
[~,t_indices] = intersect(t,t_data,'stable');
[~,t_data_indices] = intersect(t_data,t,'stable');
% [~,t_data_indices] = intersect(t_data,t(t_indices),'stable');
end