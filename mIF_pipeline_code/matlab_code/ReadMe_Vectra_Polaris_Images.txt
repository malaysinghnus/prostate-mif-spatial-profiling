Hi Malay here’s my code to read Qptiff (the MextractImage…m is an internal function that helps me extract the metadata from the QPtiff easily.
Here’s an example of how to use it :


P = Path to image qptiff folder'
imds = imageDatastore(P, 'FileExtensions','.qptiff');
Filepaths = imds.Files ; 
VPIO = VectraPolarisIO(Filepaths{1}) ;

% structure that contains useful information:
VPIO.Metadata
VPIO.Filters
VPIO.Indexes
VPIO.ImSize

% useful function if the image is a multiplex using ultivue kits
% it helps to convert the Filters name into marker names:
VPIO.Filters.Markers = filter2marker('PD-1',VPIO.Filters.Name) ;


% useful function to read the whole image or part of an image as follow:
VPIO.read(ImageIndex as define in VPIO.Indexes)
VPIO.readregion([start],[count],ImageIndex)






Let me know if it’s working properly and eventually if some functionality that u may use are missing in it.
