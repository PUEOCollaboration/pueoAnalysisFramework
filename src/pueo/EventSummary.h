#ifndef _PUEO_EVENT_SUMMARY_H_
#define _PUEO_EVENT_SUMMARY_H_

#include "TObject.h"
#include "TVector3.h" 
#include <iostream>
#include "pueo/Conventions.h"
#include "pueo/Nav.h"

namespace pueo
{

class UsefulAttitude;
class RawHeader;
class TruthEvent;

/**
 * @class EventSummary
 * @brief Common analysis format between UCorrelator and Acclaim
 *
 * Two independent analyses will fill most of the variables in these trees.
 * Needless to say, there's no guarantee that everything will be filled,
 * so be wary if something is 0 (it may not have been filled).
 * Also, member variables that have been filled may have slightly different
 * definitions between analyses. You have been warned.
 *
 * This class and its subclasses have utility functions that can be used inside TTree::Draw().
 * For example, with a TTree (called sumTree) of EventSummaries (called sum) doing
 *
 * sumTree->Draw("sum.highestPeak().dPhiWais()")
 *
 * Should produce a histogram of the reconstructed phi-angle from the WAIS divide cal pulser.
 */

class EventSummary : public TObject
{
 public:


  //------------------------------------------------------------------------------------
  /*************************************************************************************
   * Static members (for array sizes inside class)
   *************************************************************************************/
  static const Int_t maxDirectionsPerPol = 3; /// The maximum number of hypotheses storable per polarization */
  static const Int_t maxLFDirectionsPerPol = 1; /// The maximum number of LF hypotheses storable per polarization [Oct 2026 PUEO addition]
  static const Int_t peaksPerSpectrum = 3; /// The maximum number of frequency peaks per waveform spectrum
  static const Int_t numFracPowerWindows = 5;
  static const Int_t numBlastPowerBands = 3;
  static const Int_t maxNumSinSubSol = 15; // The maximum number of sine subtraction solutions to save

  //------------------------------------------------------------------------------------
  /*************************************************************************************
   * Sub-classes
   *************************************************************************************/


  /**
   * @class PointingHypothesis
   * Stores some summary information about the peak of an interferometric map.
   */
  class SourceHypothesis; // Forward class declarations for PointingHypothesis utils
  class PayloadLocation; // Forward class declarations for PointingHypothesis utils

  class PointingHypothesis
  {
   public:
    PointingHypothesis() : fContainer(NULL) { ; }
    Double_t phi = 0;  /// peak azimuth, degrees
    Double_t theta = 0; /// peak theta, degrees (NOT zenith). Negative means up, positive means down (chosen for some ungodly reason in ANITA)
    Double_t el = 0; /// peak elevation, degrees (NOT zenith) --> -1 * theta
    Double_t value = 0; /// peak value

    Double_t sigma_theta = 0;  /// sigma of theta
    Double_t sigma_phi = 0;  /// sigma of phi
    Double_t rho = 0;  /// correlation coefficient between theta and phi
    Double_t chisq = 0; /// chisq/ndof of peak finding process, if available (otherwise zero)

    Double_t snr = 0; /// snr of peak
    Double_t mapRMS = 0; /// rms of interferometric map
    Double_t mapHistoryVal = 0; /// value of average of the peak location over the past 60 min-bias events
    Double_t hwAngle = 0; /// angle with respect to triggering phi sector
    Double_t hwAngleXPol = 0; /// angle with respect to triggering phi sector in opposite polarisation
    Double_t latitude = 0;/// on continent, or -9999 if doesn't intersect
    Double_t longitude = 0;/// on continent, or -9999 if doesn't intersect
    Double_t altitude = 0;/// on continent, or -9999 if doesn't intersect
    Double_t distanceToSource = 0; /// on continent, or -9999 if doesn't intersect
    Double_t phi_separation = 0; /// angular separation from higher value peak in same event. 1000 if highest value event (i.e. first hypothesis)

    Double_t dphi_rough = 0;  /// phi - phi rough
    Double_t dtheta_rough = 0; /// theta - theta rough
    Bool_t triggered = 0; /// was this in a triggered phi sector?
    Bool_t triggered_xpol = 0; /// was this in a triggered xpol phi sector?
    Bool_t masked = 0; /// was this in a masked phi sector?
    Bool_t masked_xpol = 0; /// was this in a masked phi xpol sector?
    Double_t antennaPeakAverage = 0; /// the average of channel peaks in this direction 

    Double_t theta_adjustment_needed = 0; /// If an event barely missed the ground, it is useful to see the coordinates at which it would hit if theta adjustment by a small amount. This is the calculated small amount that leads to it hitting the ground.

    // Most basic resolution utility functions in payload coordinates relative to ADU5-aft-fore line
    Double_t dPhi(Double_t phi) const;
    Double_t dTheta(Double_t theta, bool different_sign_conventions = false) const;

    // Peak direction relative to north (N->E->S->W)
    Double_t bearing() const;
    Double_t dPhiNorth() const;

    // Find angle from stored source hypotheses
    Double_t dPhiWais() const;
    Double_t dThetaWais(bool different_sign_conventions = true) const;
    Double_t dPhiSun() const;
    Double_t dThetaSun(bool different_sign_conventions = true) const;
    Double_t dPhiLDB() const;
    Double_t dThetaLDB(bool different_sign_conventions = true) const;
    Double_t dPhiMC() const;
    Double_t dThetaMC(bool different_sign_conventions = true) const;
    Double_t dPhiTagged() const;    /// See EventSummary::sourceFromTag()
    Double_t dThetaTagged(bool different_sign_conventions = true) const;  /// See EventSummary::sourceFromTag()

    // Are you within this theta/phi of a stored hypothesis?
    Bool_t closeToMC(Double_t deltaPhiDeg, Double_t deltaThetaDeg) const;
    Bool_t closeToWais(Double_t deltaPhiDeg, Double_t deltaThetaDeg) const;
    Bool_t closeToLDB(Double_t deltaPhiDeg, Double_t deltaThetaDeg) const;
    Bool_t closeToSun(Double_t deltaPhiDeg, Double_t deltaThetaDeg) const;
    Bool_t closeToTagged(Double_t deltaPhiDeg, Double_t deltaThetaDeg) const;

    // peak direction relative to trigger information
    Double_t minAbsHwAngle() const;
    Bool_t absHwAngleLessThanAbsHwAngleXPol() const;

   private:
    //----------------------------------------------------------------------------------------------------
    // WARNING! This private nonsense is fragile, and a bit hacky.
    // The //! comment after the fContainer member means it does not persist in ROOT.
    // Please do not edit that comment.
    //----------------------------------------------------------------------------------------------------
    mutable EventSummary* fContainer = nullptr; //! WARNING! Does not persist! Get access to EventSummary that contains this PointingHypothesis
    const EventSummary* getContainer(const char* funcName) const; /// Wraps getting fContainer with a warning if NULL.
    Double_t dPhiSource(const SourceHypothesis& source) const;   // Won't work inside TTree::Draw due to limitations in TTreeFormula, so are private, use e.g. dPhiWais() instead.
    Double_t dThetaSource(const SourceHypothesis& source, bool different_sign_conventions = true) const; // Won't work inside TTree::Draw due to limitations in TTreeFormula, so are private, use e.g. dThetaWais() instead.
    void printEvent() const;
    friend class EventSummary;

    ClassDefNV(PointingHypothesis,3);
  };

  /**
   * @class WaveformInfo
   * @brief Stores information about a coherently summed waveform (filtered/unfiltered/deconvolved)
   * The coherent summing of the waveform corresponds to a direction stored in a PointingHypothesis
   * Units are assumed to be in mV, ns,and GHz. 
   */
  class WaveformInfo
  {

   public:
    WaveformInfo() : fContainer(NULL), fLastEventNumberCache(0), nwMeanCache(-1),
                     nwGradCache(-1), nwInterceptCache(-1), nwChisquareCache(-1) {; }
    Double_t snr; /// Signal to Noise of waveform

    Double_t pk2pk; // peak 2 peak value [Aug 2026 PUEO addition]
    Double_t rms; // rms of coherentsum [Aug 2026 PUEO addition]
    Double_t peakHilbert;/// peak of hilbert envelope
    Double_t rmsHilbert; // rms of hilbert envelope [Aug 2026 PUEO addition]
    
    Double_t xPolPk2pk; // Peak of xpol trace [Aug 2026 PUEO addition]
    Double_t xPolRms; // RMS of xpol trace [Aug 2026 PUEO addition]
    Double_t xPolPeakHilbert; /// Peak of xpol hilbert Envelope
    Double_t xPolRmsHilbert; // RMS of xpol hilbert Envelope [Aug 2026 PUEO addition]

    Double_t totalPower;  /// Total power in waveform
    Double_t totalPowerXpol;  /// Total power in xPol waveform

    Double_t I,Q,U,V;  /// Integral Stokes Parameters (over the entire waveform) 
    Double_t max_dI,max_dQ,max_dU,max_dV,polErr; /// instantanteous stokes parameters (computed near max_dI).
    Int_t NPointsMaxStokes; /// The number of points used in the above estimates

    /* Aug 2026 PUEO additions, all calculated using Hilbert Envelope */
    Double_t scRiseTime_10_65; // Fraction of window length it takes to integrate from 10% total power to 65% total power
    Double_t scRiseTime_20_65; // Fraction of window length it takes to integrate from 20% total power to 65% total power
    Double_t scRiseTime_30_65; // Fraction of window length it takes to integrate from 30% total power to 65% total power

    Double_t numPeaks; // Number of peaks in the waveform

    Double_t riseTime_20_80; // Rise time from 20% to 80% of peak
    Double_t riseTime_50_80; // Rise time from 50% to 80% of peak
    Double_t riseTime_20_50; // Rise time from 20% to 50% of peak

    Double_t fallTime_80_20; // Fall time from 80% to 20% of peak
    Double_t fallTime_80_50; // Fall time from 80% to 50% of peak
    Double_t fallTime_50_20; // Fall time from 50% to 20% of peak

    Double_t width_20_20;  // Width from first envelope crossing of 20 percent of peak to last
    Double_t power_20_20;  /// Power enclosed within 20_20 width

    Double_t philimpulsivity; //peak HE value divided by average of HE in windowed region

    /* ------ */

    Double_t width_50_50;  /// Width from first envelope crossing of 50 percent of peak to last
    Double_t power_50_50;  /// Power enclosed within 50_50 width

    Double_t fracPowerWindowBegins[numFracPowerWindows]; /// Narrowest width containing {10%, 20%, 30%, 40%, 50%} of the total power
    Double_t fracPowerWindowEnds[numFracPowerWindows]; /// Narrowest width containing {10%, 20%, 30%, 40%, 50%} of the total power

    Double_t impulsivityMeasure; //2*A - 1 where A is the average value of the integrated HE CDF, centered at the peak HE and integrated outwards

    Int_t numAntennasInCoherent; /// Number of antennas used to make this

    //spectrum info
    Double_t bandwidth[peaksPerSpectrum]; //[0,2,16] /// bandwidth of each peak (implementation defined, may not be comparable between analyses)
    Double_t peakFrequency[peaksPerSpectrum]; //[0,2,16] /// peak frequency of power spectrum
    Double_t peakPower[peaksPerSpectrum]; //power within +/- bandwidth of each peak
    Double_t spectrumSlope; // [-100,100,16] ///  Slope of line fit to spectrum (in log-space, so this is spectral-index)
    Double_t spectrumIntercept; // [-200,200,16] /// Intercept of line fit to spectrum (in log-space)

    /* NOT CURRENTLY FILLED FOR PUEO [Aug 2026] */

    Double_t peakVal;  /// peak value
    Double_t xPolPeakVal; /// Peak of xpol trace 

    //Shape parameters, computed using hilbert envelope
    // This should probably taken out into its own class
    Double_t riseTime_10_90; //[0,128,16]  /// Rise time of hilbert env from 10% to 90% of peak
    Double_t riseTime_10_50; //[0,128,16] /// Rise time of hilbert env from 10% to 50% of peak
    Double_t fallTime_90_10; //[0,128,16]/// Fall time of hilbert env from 90% to 10% of peak
    Double_t fallTime_50_10; //[0,128,16] /// Fall time of hilbert env from 50% to 10% of peak

    Double_t width_10_10;  //[0,128,16]/// Width from first envelope crossing of 10 percent of peak to last
    Double_t power_10_10;  /// Power enclosed within 10_10 width

    Double_t peakTime;  //[-128,384,18] /// Time that peak hilbert env occurs
    Double_t peakMoments[5];  /// moments about Peak  (1st - 5th moments)

    Double_t bandwidthMeasure; 

    Double_t localMaxToMin; //[0,4096,21] /// Largest value of local max to neighbouring local min (see Acclaim::RootTools::getLocalMaxToMin)
    Double_t localMaxToMinTime; //[0,100,16] /// Time between local maxima and minima +ve means max is before min, -ve means min is before max
    Double_t globalMaxToMin; //[0,4096,21] /// Difference between maximum and minimum voltage
    Double_t globalMaxToMinTime; //[0,128,16] /// Time between maximum and minimum volts, +ve means max is before min, -ve means min is before max

    /* ------ */

    //some utilities for polarization info
    Double_t linearPolFrac() const;
    Double_t linearPolAngle() const;
    Double_t circPolFrac() const;
    Double_t totalPolFrac() const;
    
    //utilities for instantaneous polarization info
    Double_t instantaneousLinearPolFrac() const;
    Double_t instantaneousLinearPolAngle() const;
    Double_t instantaneousCircPolFrac() const;
    Double_t instantaneousTotalPolFrac() const;

    Double_t standardizedPeakMoment(Int_t i) const;
    inline Double_t skewness(){return standardizedPeakMoment(3);}
    inline Double_t kurtosis(){return standardizedPeakMoment(4);}

    Double_t fracPowerWindowMean() const;
    Double_t fracPowerWindowGradient() const;
    Double_t fracPowerWindowIntercept() const;
    Double_t fracPowerWindowChisquare() const;

    //BinnedAnalysis changes. - JCF 9/27/2021
    Double_t snrStafford;  // SNR using RMS calculation by Sam Stafford.
    Double_t snrFifthRMS;  // 0.5 * peak2peak / (rms of 1/5 of waveform starting 3/4 of the way through)
    Double_t snrTenRMS;  // 0.5 * peak2peak / (rms of 10 secs at beginning of nonzero portion of wf)
    Double_t snrHilbert;  // average value from hilbert peak-5sec to peak + 10 sec / (average of 10 secs at beginning of nonzero portion of hilbert env)
    //End BinnedAnalysis changes

    ClassDefNV(WaveformInfo, 2);  //Incremented up to 19 per the advice of Cosmin.

   private:
    friend class EventSummary;
    void cacheQuantitiesDerivedFromNarrowestWidths() const;
    mutable EventSummary* fContainer; //! Disgusting hack, do not persist!
    mutable UInt_t fLastEventNumberCache; //! Caching variables, do not persist!
    mutable Double_t nwMeanCache;           //! Caching variables, do not persist!
    mutable Double_t nwGradCache;           //! Caching variables, do not persist!
    mutable Double_t nwInterceptCache;      //! Caching variables, do not persist!
    mutable Double_t nwChisquareCache;      //! Caching variables, do not persist!
  };

  /**
   * @class ChannelInfo
   * @Stores brief information of a channel's waveform
   */
  class ChannelInfo
  {

   public:
    /// Correct indices are set in the EventSummary constructor
    ChannelInfo() : pol(pueo::pol::kNotAPol), ant(-1) {; }

    Double_t rms; 
    Double_t avgPower;
    Double_t snr; /// Signal to Noise of waveform
    Double_t peakHilbert;/// peak of hilbert envelope

    //The following vectors have comments of form [x, y, z]. Do not delete these!
    //By putting those comments after, the float sizes are compressed, resulting in much smaller file sizes
    //for freq and phase, the format of the comments means [min_val, max_val, bits per entry] --> each value is stored as a 16 bit float
    //for amp, since the range of amplitudes isn't well constrainted, min_val = max_val = 0, meaning the range of that value is not constrainted, but whatever it is should be a 16 bit float

    std::vector<Float_t> sinsubtract_freq; //[0,1.3,16] //in GHz [Aug 2026 PUEO addition]
    std::vector<Float_t> sinsubtract_phase; //[-3.14159265,3.14159265,16] //from -pi to +pi [Aug 2026 PUEO addition]
    std::vector<Float_t> sinsubtract_amp; //[0,0,16] //in nominal mV [Aug 2026 PUEO addition]


    Double_t getPhi() const;
    inline Int_t getAnt() const {return ant;}                // could add some errors on -1 here...
    inline pueo::pol::pol_t getPol() const {return pol;} // could add some errors on 2 here...

   private:
    friend class EventSummary;
    // WARNING! THE COMMENTS TRAILING THESE AFFECT WHAT HAPPENS IN ROOT!
    // The //! comment initializer means ROOT does not store these variables when writing to files.
    // These variables are filled in the EventSummary constructor, so each ChannelInfo knows
    // its location in the ChannelInfo channels[2][48] array in EventSummary
    pueo::pol::pol_t     pol; //! DOES NOT PERSIST IN ROOT! the polarization
    Int_t                    ant; //! DOES NOT PERSIST IN ROOT! the antenna

    ClassDefNV(ChannelInfo, 6);
  };


  /**
   * @class EventFlags
   * Stores simple integer numbers based on quality cuts, calibration pulser timing, trigger type, etc.
   */
  class EventFlags
  {
   public:
    EventFlags() : pulser(NONE), hicalPath(NOT_HICAL) {; }
    /** Is this event from a cal pulser? */
    enum CalPulser
    {
      NONE,
      LDB_H, // Aug 2026 PUEO addition
      LDB_V, // Aug 2026 PUEO addition
      TD_H, // Aug 2026 PUEO addition
      TD_V, // Aug 2026 PUEO addition
      S200_H, // Aug 2026 PUEO addition
      S200_V, // Aug 2026 PUEO addition
      HICALA, // Aug 2026 PUEO addition
      HICALB, // Aug 2026 PUEO addition
      WAIS,  // is actually Hpol wais in both A3 and A4
      LDB,
      SIPLE,
      TD,
      WAIS_V, // the Vpol wais in A4
      HICAL // HICAL2 flag
    };

    enum HiCalPath
    {
      NOT_HICAL = 0,
      HICAL_DIRECT,
      HICAL_REFLECTED,
      HICAL_UNKNOWN
    };

    Int_t isGood;
    Int_t isRF;
    Int_t isPPS0Trigger;
    Int_t isHPolTrigger;
    Int_t isVPolTrigger;

    //Quality Cut Flags
    Int_t isPayloadBlast;
    Int_t strongCWFlag; // 0 is no strong CW, 1 is strong CW in H, 2 is strong CW in V, 3 is strong CW in both
    Int_t hasGlitch; //Data is flatlined in some way

    /* Aug 2026 PUEO addition */

    Double_t blastImpulsivity; //impulsivity measure for blast checking
    Double_t blastCW; //CW measure for blast checking
    Int_t isSaturated;
    Int_t isShortRun; //for short runs
    Int_t isMissingFT; //for runs with no force triggers
    Int_t isMissingPPS; //for runs with no PPS
    Int_t unsualFT; //force trigger / pps rates too high for this run
    Int_t noRF; //no RF triggers in run
    Int_t noDaqHsk; //no DAQ HSK information for htis run
    Int_t lowThermal; //Median of all channels have low RMS values
    Int_t lowChannelThermal;  //at least one channel has low RMS values
    Int_t isInDeadtime; //Event occurs in first 2 seconds of a run, before AGC and masking have settled
    Int_t allTrigsMasked; //All triggered channels are in masked off phi sectors
    Int_t isMUOSContaminated; //If MUOS is present in trigger

    /* ------ */

    CalPulser pulser;
    HiCalPath hicalPath;

    /** The fraction of nearby events that are payload blasts */
    Double_t blastFraction;

    /* NOT CURRENTLY FILLED FOR PUEO [Aug 2026] */

    Int_t isPPS1Trigger; // not used, see pueo/Convention.h
    Int_t isSoftwareTrigger;
    Int_t isMinBiasTrigger;
    Int_t nadirFlag;
    Int_t isStepFunction;

    Bool_t isVarner;
    Bool_t isVarner2;

     /** These are used to cut out payload blasts and stuf like that.
     *  The first element is the total, and then the next are by ring
     *  So to get the top ring, do 1 + pueo::ring::kTopRing, etc.
     */
    Double_t meanPower[1+pueo::ring::kNotARing];
    Double_t medianPower[1+pueo::ring::kNotARing];
    Double_t meanPowerFiltered[1+pueo::ring::kNotARing];
    Double_t medianPowerFiltered[1+pueo::ring::kNotARing];

    Double_t maxBottomToTopRatio[pueo::pol::kNotAPol];
    Int_t maxBottomToTopRatioSector[pueo::pol::kNotAPol];
    Double_t minBottomToTopRatio[pueo::pol::kNotAPol];
    Int_t minBottomToTopRatioSector[pueo::pol::kNotAPol];

    Int_t nSectorsWhereBottomExceedsTop;

    Double_t middleOrBottomPower[numBlastPowerBands];
    Double_t topPower[numBlastPowerBands];
    Int_t middleOrBottomAnt[numBlastPowerBands];
    Int_t middleOrBottomPol[numBlastPowerBands];

    /* ------ */

    ClassDefNV(EventFlags,1);
  };


  /**
   * @class PriorEventInfo
   * Information about the event immediately preceding this one in the data stream.
   * Extensible container for prior-event properties used in quality analysis.
   */
  class PriorEventInfo
  {
   public:
    PriorEventInfo() { reset(); }
    void reset() { isBlast = 0; }

    Int_t isBlast;       /// Whether the prior event was classified as a payload blast

    ClassDefNV(PriorEventInfo, 1);
  };



  /**
   * @class SourceHypothesis
   * For known sources, such as a calibration pulser
   */
  class SourceHypothesis
  {
   public:
    SourceHypothesis() { reset(); }
    Double_t theta;
    Double_t el; //just -1*theta, ie elevation where positive is up and negative is down
    Double_t phi;
    Double_t distance;

    Double_t mapValue[k::NUM_POLS];  ///what the instantaneous map value is at this source hypothesis
    Double_t mapHistoryVal[k::NUM_POLS]; /// a history of the interferometric map value for the source location
    Double_t lfMapValue[k::NUM_POLS]; /// what the instantaneous LF map value is at this source hypothesis [Oct 2026 PUEO addition]

    void reset(); /// sets all the values to nonsense.  Sorry, mapHistoryVal means this is in source now
    virtual ~SourceHypothesis() { ; }

    ClassDef(SourceHypothesis,2);
  };




  /**
   * @class MCTruth
   * Summary information from the Monte Carlo, true neutrino direction, weight, and energy.
   */
  class MCTruth : public SourceHypothesis
  {
   public:
    MCTruth() { reset(); }
    WaveformInfo wf[pueo::pol::kNotAPol];
    Double_t weight;
    Double_t energy;
    TVector3 nuDirection; //in earth centered fixed coordinates (i.e. Cartesian coordinates of neutrino far away)
    double nuTheta, nuPhi; //neutrino (not RF!) direction in payload coordinates -> ray at infinity
    double interactionTheta, interactionPhi; //neutrino interaction angle to PUEO in payload coordinates
    double interactionLon, interactionLat, interactionAlt;
    double rfExitTheta, rfExitPhi; //rf exit
    double rfExitLon, rfExitLat, rfExitAlt; 
    double balloonLon, balloonLat, balloonAlt; //balloon co-ords
    void reset();
    virtual ~MCTruth() { ; } 

    ClassDefNV(MCTruth,1);
  };




  /**
   * @class PayloadLocation
   * Contains the most important 4 numbers in the GPS data.
   */
  class PayloadLocation
  {
   public:
    PayloadLocation() { reset(); }
    PayloadLocation(const pueo::nav::Attitude* att); /// Slightly more useful constructor

    Float_t latitude;
    Float_t longitude;
    Float_t altitude;
    Float_t heading;

    Float_t prevHeading; //useful for determining rotation rate

    void reset() { latitude = -999; longitude = -999; altitude = -999; heading = -999; prevHeading = -999;};
    void update(const nav::Attitude* att); /// Copy the data from the attitude into the object

    /**
     * Convert to an Attitude object,
     * @return an Attitude object only with location information
     */
    pueo::nav::Attitude att () const {
      pueo::nav::Attitude att;
      att.longitude = longitude;
      att.latitude = latitude;
      att.altitude = altitude;
      att.heading = heading;
      return att;
    }

    ClassDefNV(PayloadLocation,1);
  };






  //------------------------------------------------------------------------------------
  /*************************************************************************************
   * Public member variables
   *************************************************************************************/
  Int_t run; /// Run
  UInt_t eventNumber; /// Event number
  UInt_t realTime; /// Time of the event
  Int_t best_pol; /// Index for most interesting polarization (0 for H, 1 for V)
  Int_t best_peak; /// Index for the most interesting peak direction (0-2)
  /*Int_t nPeaks[pueo::pol::kNotAPol]; /// Number of peaks stored in this EventSummary (might be less than maxDirectionsPerPol)*/
  std::array<int, pueo::pol::kNotAPol> nPeaks; /// Number of peaks stored in this EventSummary (might be less than maxDirectionsPerPol)

  PointingHypothesis peak[pueo::pol::kNotAPol][maxDirectionsPerPol]; /// Summaries of the event peak directions (indices of all WaveformInfo member arrays match peak index)
  WaveformInfo coherent[pueo::pol::kNotAPol][maxDirectionsPerPol]; /// Summaries of the (unfiltered) coherently summed waveforms, array index correponds to entry in peak[][]
  WaveformInfo deconvolved[pueo::pol::kNotAPol][maxDirectionsPerPol]; /// Summaries of the (unfiltered) de-dispersed coherently summed waveforms, array index correponds to entry in peak[][]
  WaveformInfo coherent_filtered[pueo::pol::kNotAPol][maxDirectionsPerPol]; /// Summaries of the filtered, coherently summed waveforms, array index correponds to entry in peak[][]
  WaveformInfo deconvolved_filtered[pueo::pol::kNotAPol][maxDirectionsPerPol]; /// Summaries of the filtered, de-dispersed, coherently summed waveforms, array index correponds to entry in peak[][]
  
  ChannelInfo channels[pueo::pol::kNotAPol][k::NUM_ANTS]; /// Summaries of each channel's waveform.
  EventFlags flags; /// Flags corresponding the event quality, trigger type, calibration pulser timing, etc.
  PriorEventInfo priorEvent; /// Information about the immediately preceding event
  SourceHypothesis sun; /// Contains location of sun in map coordinates at time of event
  SourceHypothesis ldb; /// Contains location of LDB cal pulser in map coordinates at time of event

  /*  Aug 2026 PUEO additions */
  SourceHypothesis td; /// Contains location of TD cal pulser in map coordinates at time of event
  SourceHypothesis s200; /// Contains location of S+200 cal pulser in map coordinates at time of event
  SourceHypothesis hicalA; /// Contains location of HiCalA in map coordinates at time of event
  SourceHypothesis hicalB; /// Contains location of HiCalB in map coordinates at time of event
  SourceHypothesis muos1; /// Contains location of MUOS 1 in map coordinates at time of event
  SourceHypothesis muos2; /// Contains location of MUOS 2 in map coordinates at time of event
  SourceHypothesis muos3; /// Contains location of MUOS 3 in map coordinates at time of event
  SourceHypothesis muos4; /// Contains location of MUOS 4 in map coordinates at time of event
  SourceHypothesis muos5; /// Contains location of MUOS 5 in map coordinates at time of event
  /* -- */

  /* Oct 2026 PUEO additions: LF (low frequency) interferometric map */
  std::array<int, pueo::pol::kNotAPol> nLFPeaks; /// Number of LF peaks stored (0 if the LF reconstruction did not run for this pol)
  PointingHypothesis lfPeak[pueo::pol::kNotAPol][maxLFDirectionsPerPol]; /// Summaries of the LF map peak directions, same conventions as peak[][]
  WaveformInfo lfCoherent[pueo::pol::kNotAPol][maxLFDirectionsPerPol]; /// Summaries of the LF coherently summed waveforms toward the LF map peak lfPeak[pol][dir]
  WaveformInfo lfCoherentMI[pueo::pol::kNotAPol][maxLFDirectionsPerPol]; /// Summaries of the LF coherently summed waveforms toward the MI map peak peak[pol][dir] 
  /* -- */

  PayloadLocation location; /// Reduced GPS data

  /* NOT CURRENTLY FILLED FOR PUEO [Aug 2026] */

  SourceHypothesis wais; /// Contains location of WAIS divide cal pulser in map coordinates at time of event
  MCTruth mc; /// Contains summary information about MC truth, if real data then this filled with constant, unphysical values.
  
  //BinnedAnalysis additions - JCF 9/29/2021
  //WaveformInfo inputWfRaw[pueo::pol::kNotAPol][k::NUM_ANTS];
  //WaveformInfo inputWfFiltered[pueo::pol::kNotAPol][k::NUM_ANTS];
  //End BinnedAnalysis additions

  /* -- */


  //------------------------------------------------------------------------------------
  /*************************************************************************************
   * Public member functions
   *************************************************************************************/
  // See source file for doxygen comments
  EventSummary();
  EventSummary(const RawHeader* header);
  EventSummary(const RawHeader* header, UsefulAttitude* att, const TruthEvent * truth = 0);
  void setTriggerInfomation(const RawHeader* header);
  void setSourceInformation(UsefulAttitude* pat, const TruthEvent * truth = 0);
  void zeroInternals();
  Bool_t update() const {resetNonPersistent(); return true;}

  // Utilities to find interesting entries in EventSummary
  pueo::pol::pol_t highestPol() const;
  Int_t highestPolAsInt() const;
  Int_t highestPeakInd() const;
  const PointingHypothesis& highestPeak() const;
  const WaveformInfo& highestCoherent() const;
  const WaveformInfo& highestDeconvolved() const;
  const WaveformInfo& highestCoherentFiltered() const;
  const WaveformInfo& highestDeconvolvedFiltered() const;
	
  static void setThresholdForMostImpulsive(double threshold); /// value between 0 and 1, will find the brightest peak that is within threshold as impulsive as the most impulsive peak
  static void useProbWeight(int use); //use weight_prob instead of weight for MC Truth
  pueo::pol::pol_t mostImpulsivePol(int whichMetric=0) const;
  Int_t mostImpulsivePolAsInt(int whichMetric=0) const;
  Int_t mostImpulsiveInd(int whichMetric=0) const;
  const PointingHypothesis& mostImpulsivePeak(int whichMetric=0) const;
  const WaveformInfo& mostImpulsiveCoherent(int whichMetric=0) const;
  const WaveformInfo& mostImpulsiveDeconvolved(int whichMetric=0) const;
  const WaveformInfo& mostImpulsiveCoherentFiltered(int whichMetric=0) const;
  const WaveformInfo& mostImpulsiveDeconvolvedFiltered(int whichMetric=0) const;

  inline Double_t weight(){return mc.weight > 0 ? mc.weight : 1;} /// Return the weight of the event, always returns 1 for data, the weight from MCTruth otherwise
  pueo::pol::pol_t trainingPol() const;
  Int_t trainingPolAsInt() const;
  Int_t trainingPeakInd() const;
  const PointingHypothesis& trainingPeak() const;
  const WaveformInfo& trainingCoherent() const;
  const WaveformInfo& trainingDeconvolved() const;
  const WaveformInfo& trainingCoherentFiltered() const;
  const WaveformInfo& trainingDeconvolvedFiltered() const;
  Int_t countChannelAboveThreshold(int threshold=100) const;

  //------------------------------------------------------------------------------------
 private:

  /*************************************************************************************
   * Private member variables/functions
   *************************************************************************************/
  // WARNING! THE COMMENTS TRAILING THESE AFFECT WHAT HAPPENS IN ROOT!
  // The //! comment initializer means ROOT does not store these variables when writing to files.
  // We want to keep it this way, since they are only used to cache the results of the utility
  // funtions to find the highest peak and peak nearest the monte carlo truth info.
  mutable Int_t                fHighestPeakIndex;  //! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding highest peak
  mutable pueo::pol::pol_t fHighestPol;        //! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding highest peak
  mutable Int_t                fTrainingPeakIndex; //! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding peak training peak (pulser/mc peak)
  mutable pueo::pol::pol_t fTrainingPol;       //! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding peak training peak (pulser/mc peak)
  mutable Int_t                fMostImpulsiveIndex;//! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding most impulsive waveform
  mutable pueo::pol::pol_t fMostImpulsivePol;  //! DOES NOT PERSIST IN ROOT! Internal index to cache result of finding most impulsive waveform
  mutable UInt_t               fLastEventNumber;   //! DOES NOT PERSIST IN ROOT! To check for stale caching variables


  void findHighestPeak() const;
  void findTrainingPeak() const;
  void findMostImpulsive(int whichMetric) const;
  void resetNonPersistent() const;
  const SourceHypothesis* sourceFromTag() const;

  ClassDefNV(pueo::EventSummary, 2);
};
}

#endif
