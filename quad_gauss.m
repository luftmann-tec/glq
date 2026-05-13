%[text] # quad\_gauss
%[text] Gauss-Legendre Quadrature Integration.
%[text] This program perform Gauss-Legendre Quadrature Integration.
%[text] $\\int\_a^bf(x)\\,\\mathrm{d}x=\\frac{b-a}{2}\\int\_{-1}^1f\\left(\\frac{(b-a)t+b+a}{2}\\right)\\,\\mathrm{d}t$
%[text] This program is mostly based on the ones presented in Nakamura \[1\]. Extra information of the Theoretical Framework can be found in Bourden and Faires \[2\].
function [I,x,w] = quad_gauss(f,a,b,n)
% arguments (Input)
%     x
%     y
% end
% 
% arguments (Output)
%     z
% end
%[text] Determination of roots of Legendre polynomial \[3\].
%[text] $P\_n(x)=\\frac{2n-1}{n}xP\_{n-1}(x)-\\frac{n-1}{n}P\_{n-2}(x)\\quad\n\\begin{cases}\nP\_0(x)=1\\\\\nP\_1(x)=x\n\\end{cases}$
pbb=1;
pb=[1 0];

if n==0
    pn=pbb;
elseif n==1
    pn=pb;
else
    for k = 2:n
        pn = ((2*k-1)*[pb 0]-(k-1)*[0 0 pbb])/k;
        pbb = pb;
        pb = pn;
    end
end

x=roots(pn).';
x=sort(x);
%[text] Determination of weights
%[text] $w\_i=\\int\_{-1}^1\\prod\_{j=1,j\\neq1}^n\\frac{x-x\_j}{x\_i-x\_j}\\,\\mathrm{d}x$
w=zeros(1,n);

for i=1:n
    q=x;
    q(i)=[];
    Q=x(i)-q;
    Q=prod(Q);
    p=poly(q)/Q;
    P=polyint(p);
    w(i)=polyval(P,1)-polyval(P,-1);
end
%[text] $I=\\frac{b-a}{2}\\sum\_{i=1}^nw\_if(z\_i)$
z=f(((b-a)*x+b+a)/2);
I=(b-a)*(w*z.')/2;

end

%%
%[text] ## References
%[text] \[1\] Shoichiro Nakamura. *Análisis Numérico y Visualización Gráfica con MATLAB*®. Naucalpan de Juárez, Méx.: Prentice Hall, 1996.
%[text] \[2\] Richard L. Burden y J. Douglas Faires. *Análisis Numérico*. 3.a ed. México, D.F.: Grupo Editorial Iberoamérica, 1985.
%[text] \[3\] Murray R. Spiegel. *Manual de fórmulas y tablas matemáticas*. Schaum. México, D.F.: McGraw-Hill, 1968.

%[appendix]{"version":"1.0"}
%---
