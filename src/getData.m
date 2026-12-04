function data = getData(par)
% GETDATA Läser data från cachen par.cacheFile, eller från Excel första gången.
% Ta bort cachefilen när Excel-filerna har ändrats.

if isfile(par.cacheFile)
  load(par.cacheFile, 'data');
  return
end
oisFile = par.oisFile;
if ~isfile(oisFile), oisFile = ''; end
data = loadData(par.dataFile, oisFile, par.oisField);
save(par.cacheFile, 'data');
end
