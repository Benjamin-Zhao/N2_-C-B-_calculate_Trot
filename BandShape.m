function [ F ]=BandShape(waveLength, T, W, Vup, Vdown)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
c=299776000;
h=6.623E-34;
k=1.38E-23;
Na=1;
YpqB=[59619.2 1.6374 0.0000063;
      1733.391 -0.01791 0.00000013;
      -14.1221 -0.00007647 0;
      -0.05688 0.000001791 0;
      0.003612 0.0000007647 0;
      -0.0001109 0.00000007791 0;];
YpqC=[89136.6 1.82473 0.0000064;
      2047.178 -0.018683 0.0000003;
      -28.445 -0.002275 0;
      2.08833 0.000733 0;
      -0.535 -0.00015 0;
      0.0105 0.0000733 0;];  
maxJ=60;
BvList=[181.6,179.2,176.8,174.1,170.6];
Bv=BvList(Vup+1);     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for J1=0:1:maxJ    
    waveLengthP(J1+1)=0;
    waveLengthQ(J1+1)=0;
    waveLengthR(J1+1)=0;
    for p=0:1:5
        for q=0:1:2
            waveLengthP(J1+1)=waveLengthP(J1+1)+Na*YpqC(p+1,q+1)*(Vup+0.5)^p*(J1*(J1+1))^q-YpqB(p+1,q+1)*(Vdown+0.5)^p*((J1+1)*(J1+2))^q;
            waveLengthQ(J1+1)=waveLengthQ(J1+1)+Na*YpqC(p+1,q+1)*(Vup+0.5)^p*(J1*(J1+1))^q-YpqB(p+1,q+1)*(Vdown+0.5)^p*(J1*(J1+1))^q;
            waveLengthR(J1+1)=waveLengthR(J1+1)+Na*YpqC(p+1,q+1)*(Vup+0.5)^p*(J1*(J1+1))^q-YpqB(p+1,q+1)*(Vdown+0.5)^p*((J1-1)*J1)^q;
        end
    end
    waveLengthP(J1+1)=1/waveLengthP(J1+1)*1E7;
    waveLengthQ(J1+1)=1/waveLengthQ(J1+1)*1E7;
    waveLengthR(J1+1)=1/waveLengthR(J1+1)*1E7;    
end
waveLengthP(1)=0;
waveLengthQ(1)=0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
FP(1)=0;
FQ(1)=0;
for J1=1:1:maxJ
    if 0
        FP(J1+1)=(6*J1-10/J1)*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;
        FQ(J1+1)=(10/J1+10/(J1+1))*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;
        FR(J1+1)=(6*(J1+1)-10/(J1+1))*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;        
    else
        FP(J1)=(J1*(J1+2)/(J1+1))*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;
        FQ(J1)=((2*J1+1)/(J1*(J1+1)))*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;
        FR(J1)=((J1+1)*(J1-1)/J1)*exp(-h*c*Bv*J1*(J1+1)/(k*T))/T;
    end
end    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for num=1:1:length(waveLength)
    FP_sum(num)=0;
    FQ_sum(num)=0;
    FR_sum(num)=0;           
    for kk=1:1:length(FP)
        FP_sum(num)=FP_sum(num)+FP(kk)*exp(-((waveLength(num)-waveLengthP(kk))/W).^2);         
    end
    for kk=1:1:length(FQ)
        FQ_sum(num)=FQ_sum(num)+FQ(kk)*exp(-((waveLength(num)-waveLengthQ(kk))/W).^2);         
    end
    for kk=1:1:length(FR)
        FR_sum(num)=FR_sum(num)+FR(kk)*exp(-((waveLength(num)-waveLengthR(kk))/W).^2);         
    end
    F(num)=FP_sum(num)+FQ_sum(num)+FR_sum(num);            
end
F=F./max(F);
F=F';
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%