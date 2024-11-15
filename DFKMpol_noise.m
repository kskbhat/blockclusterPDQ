function[Uopt,Vopt,Hopt,LFV] = DFKMpol_noise(X,k,c,b1,b2,stand,RS,conv,maxit)
%
% usage
% [Uopt,Vopt,Hopt,LFV]=DFKMpol_noise(X,3,2,0.5,0.5,1,10,10^-6,10^3);
%
% input
% X      data matrix
% k      number of clusters in unit partition
% c      number of clusters in variable partition
% b1     polynomial fuzzifier in unit partition (usually b1=0.5)
% b2     polynomial fuzzifier in variable partition (usually b2=0.5)
% stand  =1 if standardization required
% RS     number of random starts (first starting point: FKM solutions)
% conv   convergence criterion (eg 10^-6)
% maxit  maximum number of iterations (eg 10^3)
%
% output
% Uopt   unit membership degree matrix
% Vopt   variable membership degree matrix
% Hopt   prototype matrix
% LFV    loss function values upon convergence
%

% set-up
[n,p] = size(X); 
fopt = Inf;
LFV = zeros(RS,1);

% standardization
if stand == 1
    Jm = eye(n) - (1/n)*ones(n);
    X = Jm*X/diag(std(X,1));
end

% delta values
[~,~,Hdelta,~] = DFKMpol(X,k,c,b1,b2,0,RS,conv,maxit);
deltaU = zeros(k,1);
for g = 1:k
    delta = 0;
    for i = 1:n
        for j = 1:p
            for h = 1:c
                delta = delta + (X(i,j)-Hdelta(g,h))^2;
            end
        end
    end
    deltaU(g) = delta/(n*p*c);
end
deltaV = zeros(c,1);
for h = 1:c
    delta = 0;
    for i = 1:n
        for j = 1:p
            for g = 1:k
                delta = delta + (X(i,j)-Hdelta(g,h))^2;
            end
        end
    end
    deltaV(h) = delta/(n*p*k);
end

deltaUV = mean(deltaV);
for rs = 1:RS
    % rational starting point
    if rs == 1
        [U,~] = FKM(X,2,k);
        [V,~] = FKM(X',2,c);
    % random starting point
    else
        U = rand(n,k);
        for i = 1:n
            U(i,:) = U(i,:)/sum(U(i,:));
        end
        V = rand(p,c);
        for j = 1:p
            V(j,:) = V(j,:)/sum(V(j,:));
        end
    end
    su = sum((((1-b1)/(1+b1)).*U.^2+(2*b1/(1+b1)).*U));
    sv = sum((((1-b2)/(1+b2)).*V.^2+(2*b2/(1+b2)).*V));
    H = diag(1./su)*((((1-b1)/(1+b1)).*U.^2+(2*b1/(1+b1)).*U))'*X*((((1-b2)/(1+b2)).*V.^2+(2*b2/(1+b2)).*V))*diag(1./sv);
    % loss function value
    f = fobjpfnoise(X,H,U,V,b1,b2,deltaU,deltaV,deltaUV);
    fold = f+2*conv;

    % iterative loop
    iter = 0;
    while and(abs(f - fold) > conv, iter < maxit)
        iter = iter + 1;
        fold = f;

        % update of U (V, H fixed)
        Vn = max(1-sum(V,2), 0);
         for i = 1:n
            uD = zeros(k+1,1);
            for g = 1:k
                dig = 0;
                for j = 1:p
                    for h = 1:c
                        dig = dig + (X(i,j)-H(g,h))^2*(((1-b2)/(1+b2)).*V(j,h).^2+(2*b2/(1+b2)).*V(j,h)); 
                    end
                    dig = dig + deltaU(g)*(((1-b2)/(1+b2)).*Vn(j).^2+(2*b2/(1+b2)).*Vn(j));
                end
                uD(g) = dig;
            end
            % den added part n.1
            dNV = 0;
            for j = 1:p
                for h = 1:c
                    dNV = dNV + deltaV(h)*(((1-b2)/(1+b2)).*V(j,h).^2+(2*b2/(1+b2)).*V(j,h)); 
                end
            end
            % den added part n.2
            dNUV = 0;
            for j = 1:p
                dNUV = dNUV + deltaUV*(((1-b2)/(1+b2)).*Vn(j).^2+(2*b2/(1+b2)).*Vn(j));
            end
            uD(k+1) = dNV + dNUV;
            dS = sort(uD);
            ki = 1;
            kok = 1;
            while ki <= k
                if dS(ki)*sum(1./dS(1:ki)) <= 1/b1+ki-1
                    kok = ki;
                    ki = ki+1;
                else
                    ki = k+1;
                end
            end
            for g = 1:k
                U(i,g) = 1/(1-b1)*((1+b1*(kok-1))/(uD(g)*sum(1./dS(1:kok)))-b1);
                if U(i,g) < 0
                    U(i,g) = 0;
                end
            end
         end
       
        % update of V (U, H fixed)
        Un = max(1-sum(U,2), 0);
        for j = 1:p
            vD = zeros(c+1,1);
            for h = 1:c
                djh = 0;
                for i = 1:n
                    for g = 1:k
                        djh = djh + (X(i,j)-H(g,h))^2*(((1-b1)/(1+b1)).*U(i,g).^2+(2*b1/(1+b1)).*U(i,g)); 
                    end
                    djh = djh + deltaV(h)*(((1-b1)/(1+b1)).*Un(i).^2+(2*b1/(1+b1)).*Un(i));
                end
                vD(h) = djh;
            end
            % den added part n.1
            dNU = 0;
            for i = 1:n
                for g = 1:k
                    dNU = dNU + deltaU(g)*(((1-b1)/(1+b1)).*U(i,g).^2+(2*b1/(1+b1)).*U(i,g)); 
                end
            end
            % den added part n.2
            dNUV = 0;
            for i = 1:n
                dNUV = dNUV + deltaUV*(((1-b1)/(1+b1)).*Un(i).^2+(2*b1/(1+b1)).*Un(i));
            end
            vD(c+1) = dNU + dNUV;
            dS = sort(vD);
            ci = 1;
            cok = 1;
            while ci <= c
                if dS(ci)*sum(1./dS(1:ci)) <= 1/b2+ci-1
                    cok = ci;
                    ci = ci+1;
                else
                    ci = c+1;
                end
            end
            for h = 1:c
                V(j,h) = 1/(1-b2)*((1+b2*(cok-1))/(vD(h)*sum(1./dS(1:cok)))-b2);
                if V(j,h) < 0
                    V(j,h) = 0;
                end
            end
        end

        % update of H (U, V fixed)
        su = sum((((1-b1)/(1+b1)).*U.^2+(2*b1/(1+b1)).*U));
        sv = sum((((1-b2)/(1+b2)).*V.^2+(2*b2/(1+b2)).*V));
        H = diag(1./su)*((((1-b1)/(1+b1)).*U.^2+(2*b1/(1+b1)).*U))'*X*((((1-b2)/(1+b2)).*V.^2+(2*b2/(1+b2)).*V))*diag(1./sv);

        % loss function value
        f = fobjpfnoise(X,H,U,V,b1,b2,deltaU,deltaV,deltaUV);
    end
    
    LFV(rs) = f;
    % check optimal solution 
    if f < fopt
        fopt = f;
        Uopt = U;
        Vopt = V;
        Hopt = H;
    end
end