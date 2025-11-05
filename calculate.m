clc;
clear;
Vup = 0;
Vdown = 0;
Width =3;
scanS = readmatrix('wavelength');
T= 1500;
 [ F ]=BandShape(scanS, T, Width, Vup, Vdown);
plot(scanS,F,'-b');
for i=1:10
    T=280+400*i;
    [ F ]=BandShape(scanS, T, Width, Vup, Vdown);
    plot(scanS,F,'-b');hold on

    W1(i)=F(686);
    W2(i)=F(1086);
end
R=W1./W2;
