// Import studyArea and trainingPoints with integer class and split=train/test from disjoint spatial blocks.
var year=2025;
var image=ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').filterBounds(studyArea).filterDate(ee.Date.fromYMD(year,1,1),ee.Date.fromYMD(year,4,1)).map(function(i){return i.select('SR_B[2-7]').multiply(.0000275).add(-.2).updateMask(i.select('QA_PIXEL').bitwiseAnd(63).eq(0)).updateMask(i.select('QA_RADSAT').eq(0));}).median().clip(studyArea);
var samples=image.sampleRegions({collection:trainingPoints,properties:['class','split'],scale:30,tileScale:4});
var model=ee.Classifier.smileRandomForest(150,null,1,.5,null,42).train(samples.filter(ee.Filter.eq('split','train')),'class',image.bandNames());
var matrix=samples.filter(ee.Filter.eq('split','test')).classify(model).errorMatrix('class','classification');
print('Holdout confusion matrix',matrix);print('F1',matrix.fscore());Map.addLayer(image.classify(model).randomVisualizer(),{},'Land cover');
