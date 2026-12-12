// Import your verified polygon as studyArea in the GEE Code Editor.
var aoi=studyArea;
var col=ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
.filterBounds(aoi).filterDate('2025-01-01','2025-04-01').filter(ee.Filter.eq('PROCESSING_LEVEL','L2SP'))
.map(function(i){
 var q=i.select('QA_PIXEL');
 var mask=q.bitwiseAnd(63).eq(0).and(q.bitwiseAnd(128).eq(0)).and(i.select('QA_RADSAT').eq(0)).and(i.select('ST_QA').multiply(.01).lte(3)).and(i.select('ST_CDIST').multiply(.01).gte(1));
 var sr=i.select(['SR_B3','SR_B4','SR_B5','SR_B6'],['G','R','N','S']).multiply(.0000275).add(-.2);
 function ix(a,b,n){var d=sr.select(a).add(sr.select(b));return sr.select(a).subtract(sr.select(b)).divide(d).updateMask(d.gt(1e-6)).rename(n);}
 var out=i.select('ST_B10').multiply(.00341802).add(149).subtract(273.15).rename('LST').addBands([ix('N','R','NDVI'),ix('S','N','NDBI'),ix('G','N','NDWI')]);
 return out.updateMask(mask).updateMask(out.mask().reduce(ee.Reducer.min())).copyProperties(i,['system:time_start']);
});
var obs=col.select('LST').count().clip(aoi);
var comp=col.median().clip(aoi).updateMask(obs.gte(3));
Map.centerObject(aoi,11);print('Scenes',col.size());
Map.addLayer(comp.select('LST'),{min:20,max:45,palette:['313695','74add1','ffffbf','f46d43','a50026']},'LST (C)');
Map.addLayer(comp.select('NDVI'),{min:-.2,max:.8,palette:['8c510a','ffffff','01665e']},'NDVI',false);
Map.addLayer(comp.select('NDBI'),{min:-.5,max:.5,palette:['2166ac','ffffff','b2182b']},'NDBI',false);
Map.addLayer(comp.select('NDWI'),{min:-.5,max:.5,palette:['a6611a','ffffff','018571']},'NDWI',false);
Map.addLayer(obs,{min:0,max:12,palette:['red','yellow','green']},'Valid observations',false);
print('Exploratory LST only: reference-normalized analysis uses Python pipeline.');
