This folder contains four different datasheets:
- Two datasheets for Mission 6: 1 humpback and 1 minke whale datasheet
  - Mission6_HUWH.csv (HUWH = humpback whale)
  - Mission6_MIWH.csv (MIWH = minke whale)
- Two datasheets for Mission 7: 1 humpback and 1 minke whale datasheet
  - Mission 7_HUWH.csv
  - Mission 7_MIWH.csv

Each document was generated to address possible detections by hour made by either the Low Frequency Detection and Classification System (LFDCS; humpback whales; Baumgartner and Mussoline 2011) or MinkeNet (minke whales; Mouy et al., 2025) algorithms. 

These files are in .csv format. Each row of a dataset represents the number of possible detections of that species made by the LFDCS or MinkeNet and the manually verified count of true detections made within that hour. Each file contains the following variables:
- start_date --> the start date (MM/DD/YY) of that hour bin of the recording analyzed
- start_time --> the start time (hh:mm:ss) of that hour bin of the recording analyzed
- end_date --> the end date (MM/DD/YY) of that hour bin of the recording analyzed
- end_time --> the end time (hh:mm:ss) of that our bin of the recording analyzed
- sum --> the total number of detections of that species made by the algorithm for that hour bin (these are unverified detections)
- Manual_Review --> 0 = "no true detections for this hour"; 1 = "at least true detection(s) for this hour, following NOAA whale call ID protocol for LFDCS (similar protocol copied for MinkeNet)"; 2 = "possible detections for this hour"
- num_true_positives_pitchtracked = the number of manually (user) verified whale calls of that species that were identified by the algorithm within that hour
