% Este codigo presenta el desarrollo del algoritmo MODE, es decir,
% Optimizacion Multiobjetivo con Evolucion Diferencial

% Desarrollado por Marco Penaloza
% Fecha: 09 de abril de 2026

clear % Limpiar variables
clc % Limpiar ventana de comandos

%% Configuraciones del problema
    D = 30; % Numero de parametros de cada individuo 
    lb = zeros(1,30); % Cotas inferiores para cada caracteristica [1xD]
    ub = ones(1,30); % Cotas superiores para cada caracteristica [1xD]

%% Parametros de configuracion del algoritmo de optimizacion
    NP = 200; % Numero de individuos de cada generacion 
    gmax = 100; % Numero maximo de generaciones 
    CR = 0.5; % Factor de cruza \in [0,1)
    F = 0.5; % Factor de mutacion \in [0,1)
    gamma = 0.7;

%% Generacion de la poblacion inicial aleatoria
    X = rand(NP,D) .* (ub - lb) + lb; % Asiganacion de la primera generacion

%% Inicializacion del archivo de soluciones no dominadas
    factibles = solFactibles(X);
    noDominadas = solNoDominadas(factibles);

%% Graficar
    grafEspaFun(X,[0 2],[0 3])
    pause
%% Ciclo principal
    for g = 1:1:gmax
       %% Mutacion
       U = mutacion(X,CR,gamma,F,lb,ub);
       
       %% Seleccion
       X = seleccion(X,U);

       %% Actualizacion de archivo de soluciones no dominadas
       noDominadas = actualizarNoDominadas(noDominadas,X);

       %% Graficar
        grafEspaFun(X,[0 2],[0 3])
        pause(0.10)
    end
figure(2)
grafEspaFun(noDominadas,[0 2],[0 3])

%% Funcion de costo f1
function f1 = f1(x)
f1 = x(1);
end
%% Funcion de costo f2
function f2 = f2(x)
g = 1 + (9/30)*sum(x(2:30));
f2 = g*(1-(x(1)/g)^2);
end

%% Restricciones de desigualdad
function G = G(x)
% Aqui se definen las restricciones de desigualdad siguiendo
% el formato gi(x) <= 0
    g1 = x*0;

% Todas las restricciones deben agruparse en el arreglo c siguiendo
% la estructura: c = [g1 g2 ... gk]
    c = g1;

% Al final se suman los cuadrados de las violaciones a cada restriccion
% y ese es el valor que se devuelve
    G = sum((max(c,0)).^2);
end

%% Restricciones de igualdad
function H = H(x)
epsilon = 0.001;
% Aqui se definen las restricciones de igualdad siguiendo
% el formato hi(x) <= 0
    h1 = 0*x; 
% Todas las restricciones deben agruparse en el arreglo c siguiendo
% la estructura: c = [h1 h2 ... hk]
    c = h1;

% Al final se suman los cuadrados de las violaciones a cada restriccion
% y ese es el valor que se devuelve
    H = sum(max(abs(c)-epsilon,0));
end
    
%% Operador de seleccion
function XNueva = seleccion(X,U)
    N = size(X,1); % Numero de soluciones por generacion
    XNueva = zeros(size(X));
    X = [X;U]; % Union de padres e hijos
    disponibles = N; % Lugares disponibles para siguiente generacion
    asignados = 0; % Lugares asignados de la siguiente generacion 
    while disponibles>0
        factibles = solFactibles(X);
        if isempty(factibles)
            factibles = X; % Si no hay factibles se usan todas
        end
        noDominadas = solNoDominadas(factibles);
        n = size(noDominadas,1); % Cantidad de soluciones no dominadas
        if(n < disponibles)
            XNueva(asignados+1:asignados+n,:) = noDominadas;
            asignados = asignados + n;
            disponibles = disponibles - n;
            X = setdiff(X,noDominadas,'rows');
        else
            noDominadas = ordenarCrowding(noDominadas);
            noDominadas = noDominadas(1:disponibles,:);
            XNueva(asignados+1:asignados+disponibles,:) = noDominadas;
            disponibles = 0;
        end
    end
end

%% Ordenamiento de un conjunto de soluciones segun su valor de crowding
function X = ordenarCrowding(X)
    if(size(X,1)>2)
    crowding = valorCrowding(X);
    [~,I] = sort(crowding,"descend");
    X = X(I,:);
    end
end

%% Calculo de valores de crowding
function crowding = valorCrowding(X)
    N = size(X,1); % Cantidad de valores a calcular
    F1 = zeros(N,1); % Vector para evaluar con f1
    F2 = zeros(N,1); % Vector para evaluar con f2
    
    for i = 1:1:N
        F1(i) = f1(X(i,:));
        F2(i) = f2(X(i,:));
    end
    
    crowding = zeros(N,1); % Inicializar crowding
    
    [F1, I1] = sort(F1); % Reordenar respecto a f1
    
    crowding(I1(1)) = Inf; % Primer punto con distancia infinita
    crowding(I1(end)) = Inf; % Ultimo punto con distancia infinita
    
    % Calculo de la distancia de crowding en f1
    den = F1(end)-F1(1);
    if(den == 0); den = 1; end
    for i = 2:N-1
        crowding(I1(i)) = crowding(I1(i))+(F1(i+1) - F1(i-1))/den;
    end
    
    [F2, I2] = sort(F2); % Reordenar con respecto a f2
    
    crowding(I2(1)) = Inf; % Primer punto con distancia infinita
    crowding(I2(end)) = Inf; % Ultimo punto con distancia infinita
    
    den = (F2(end) - F2(1));
    if(den==0); den = 1; end
    % Calculo de la distancia de crowding en f2
    for i = 2:N-1    
        crowding(I2(i)) = crowding(I2(i)) + (F2(i+1) - F2(i-1))/den;
    end

end


%% Operador de mutacion
function U = mutacion(X,CR,gamma,F,lb,ub)
    N = size(X,1); % Numero de vectores de X
    D = size(X,2); % Numero de elementos en vectores de X
    U = zeros(size(X)); % Inicializacion de la poblacion de hijos

    % La funcion obtenerBest devuelve un "dom" = 1 si "x" es domindado, o
    % bien, "dom = 0" si no lo es. Tambien devuelve un valor de "pbest" que
    % debe ser utilizado para el calculo del vector mutante
    for i=1:1:N
        %% Mutacion
            x = X(i,:); % Individuo
            [dom, pbest] = obtenerBest(x,X);
            i_candidatos = setdiff(1:N,i); % 2 indices aleatorios    
            r = i_candidatos(randperm(length(i_candidatos),2));
            if(dom) 
                v = gamma*pbest + (1-gamma)*x + F*(X(r(1),:) - X(r(2),:));
            else
                v = x + F*(X(r(1),:) - X(r(2),:));
            end

        %% Cruza
            u = zeros(1,D); % Inicializacion vector hijo
            for j = 1:1:D
                if(rand()<CR)
                    u(1,j) = v(1,j);
                else
                    u(1,j) = x(1,j);
                end
            end
        %% Control de limites
            u = max(u, lb);
            u = min(u, ub);
        %% Adicion del hijo
            U(i,:) = u;
    end
end

function [dom, pbest] = obtenerBest(x,X)
    dominantes = conjuntoDominancia(x,X);
    if(isempty(dominantes))
        dom = false;
        pbest = x;
    else
        dom = true;
        r = randi([1,size(dominantes,1)]); % Indice aleatorio
        pbest = dominantes(r,:);
    end
end

%% Conjunto de dominancia
% Esta funcion devuelve el conjunto de soluciones en X que dominan a la
% solucion x y que son factibles.
function dominantes = conjuntoDominancia(x,X)
    X = solFactibles(X);
    dominantes = zeros(size(X));
    domCont = 0; % Contador de soluciones dominantes
    for i=1:1:size(X,1)
        if(dominancia(x,X(i,:)) == 2)
            domCont = domCont + 1;
            dominantes(domCont,:) = X(i,:);
        end
    end
    if(domCont > 0)
        dominantes = dominantes(1:domCont,:);
    else 
        dominantes = [];
    end
end

%% Filtrado de soluciones factibles
function factibles = solFactibles(X)
    factibles = zeros(size(X)); % Predefinicion para evitar crecimiento iterativo
    contFac = 0; % Contador de soluciones factibles
    for i=1:1:size(X,1)
        x = X(i,:);
        if((H(x)+G(x)) == 0)
            contFac = contFac + 1; % Se contabilizan las soluciones factibles
            factibles(contFac,:) = x; % Se concatenan las soluciones factibles
        end
    end
    if(contFac > 0)
        factibles = factibles(1:contFac,:);
    else
        factibles = [];
    end
end


%% Filtrado de soluciones no dominadas
function noDominadas = solNoDominadas(X)
   noDominadas = zeros(size(X)); % Predefinicion para evitar crecimiento iterativo
    contNoDom = 0; % Contador de soluciones no dominadas
    for i=1:1:size(X,1)
        x = X(i,:);
        if(noDominancia(x,X))
            contNoDom = contNoDom + 1; % Se contabilizan las soluciones no dominadas
            noDominadas(contNoDom,:) = x; % Se concatenan las soluciones no domindas
        end
    end
    if(contNoDom > 0)
        noDominadas = noDominadas(1:contNoDom,:);
    else
        noDominadas = [];
    end
end

%% Actualizar archivo de soluciones no dominadas
function noDominadas = actualizarNoDominadas(noDominadas,Xbest)
    canNoDominados = zeros(size(Xbest)); % Candidatos no dominados
    conCanNoDominados = 0; % Contador de candidatos no dominados
    for i=1:1:size(Xbest,1)
        x = Xbest(i,:);
        if(noDominancia(x,noDominadas))
        conCanNoDominados = conCanNoDominados + 1;
        canNoDominados(conCanNoDominados,:) = x;
        end
    end
    if(conCanNoDominados>0)
        noDominadas = [noDominadas; canNoDominados(1:conCanNoDominados,:)];
        noDominadas = solNoDominadas(noDominadas);
    end
end

%% Comparacion de dominancia entre una solucion y un conjunto de soluciones
    % Esta funcion determina si la solucion candidata x es dominada por
    % alguna de las soluciones del conjunto X. Devuelve un true si no es
    % dominada y false si es dominada
function noDominancia = noDominancia(x,X)
    noDominancia = true;
    for i=1:1:size(X,1)
        if(dominancia(x,X(i,:)) == 2)
            noDominancia = false;
            break;
        end
    end
end

%% Determinar dominancia entre dos soluciones
function dominancia = dominancia(X1,X2)
    F1 = [f1(X1), f2(X1)];
    F2 = [f1(X2), f2(X2)];
    if(sum(F1<=F2) == 2 && sum(F1<F2)>=1)
        dominancia = 1;
    elseif(sum(F2<=F1) == 2 && sum(F2<F1)>=1)
        dominancia = 2;
    else
        dominancia = 0;
    end
end

%% Funciones para graficar
function grafEspaFun(X,xl,yl)
    N = size(X,1);
    F1 = zeros(1,N);
    F2 = zeros(1,N);
    for i=1:1:N
        F1(i) = f1(X(i,:));
        F2(i) = f2(X(i,:));
    end
    plot(F1,F2,'x')
    xlim(xl)
    ylim(yl)
end
