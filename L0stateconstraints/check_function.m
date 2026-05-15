function [y] = check_function(f,p);
% [y] = check_function(f,px,py);
%
% testet, ob y eine Funktion, ein Skalar oder ein zu p passende(r)
% Vektor/Matrix ist. Es wird ein(e) Vektor/Matrix ausgegeben:
% 3 Faelle:
% 1. f ist schon passende(r) Vektor/Matrix, dann wird dieser zurueckgegeben
% 2. f ist eine Funktion, dann wird f(p) zurueckgegeben.
% 3. f ist ein Skalar, dann wird f(p)=f=constant zurueckgegeben.
% Hilfsfunktion zu interior_points.m
%
% uwe pruefert 8.1.04
% getestet...
px = p(1,:);
py = p(2,:);
if isempty(f), 
    error('f muss angegeben werden');
elseif isa(f,'function_handle'),
    % Fall 2: Funktion
    y=feval(f,px,py);
    dim = size(y);
    if dim(1) == 1,
        % Zeilenvektor
        y=y';
        % Spaltenvektor
    end;
elseif max(size(f))==1,
    % Fall 3: Skalar
    y = f*ones(size(px));
    dim = size(y);
    if dim(1) == 1,
        % Zeilenvektor
        y=y';
        % Spaltenvektor
    end;
elseif max(size(f))==max(size(px)),
    % Fall 1: Vektor
    y = f;
    dim = size(y);
    if dim(1)==1,
        y=y';
    end;
else
    error('f fehlerhaft definiert');
end;
