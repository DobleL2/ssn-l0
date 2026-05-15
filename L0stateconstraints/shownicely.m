function table=shownicely(RLabels, CLabels, DMAT)
% :)

CNames={};
for i=1:length(RLabels)
RNames{1,i}=num2str(RLabels(i));
end
CNames=CLabels;

  table=array2table(DMAT, 'VariableNames', CNames,'Rownames',RNames);