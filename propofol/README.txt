Closed-Loop Control of Propofol Anaesthesia in Patients with Heart Disease
Ziauddin University - Biomedical Control Systems + Biomedical Signal Processing

HOW TO RUN

1. Open MATLAB and cd into this folder.
2. Run the tasks in order, or run run_all_propofol.m to do all of them:

     task01_data               pick and download the recordings      -> out/s01_cases.mat
     task02_filters     the filter chain on real EEG          -> out/s02_clean.mat
     task03_features    epochs, spectra, features, labels     -> out/s03_features.mat
     task04_classify    depth classifier and the ablation     -> out/s04_classify.mat
     task05_index       calibrated index and its delay        -> out/s05_index.mat
     task06_plant       the patient as a system               -> out/s06_plant.mat
     task07_tuning      four controllers, tuned and refined   -> out/s07_gains.mat
     task08_loop        the closed loop with the supervisor   -> out/s08_loop.mat
     task09_argument    scenarios, the two tables             -> out/s09_results.mat
     task10_gui         a viewer over all of it

     make_stubs_propofol  placeholder s01 + s05, so 06 and 07 can run early

3. Every number you might want to change lives in params_propofol.m. Nothing else.

SPLITTING THE WORK BETWEEN TWO PEOPLE

  task06 is the only place the two halves meet. It needs exactly two things
  from the signal side: a downloaded recording to fit the concentration-to-depth
  curve on (task01), and the measurement delay tau_bsp (task05). Nothing else
  in task06, and nothing at all in task07, depends on tasks 01 to 05.

  So one person can run tasks 01 to 05 while another runs 06 and 07, like this:

    person A:  task01 -> task02 -> task03 -> task04 -> task05
    person B:  run make_stubs_propofol.m once, then task06 -> task07

  make_stubs_propofol.m writes placeholder s01_cases.mat and s05_index.mat so task06 has
  something to load. task06 and task07 both print a loud STUBBED RUN banner
  while those placeholders are in place.

  When person A finishes, copy their out/s01_cases.mat and out/s05_index.mat
  over person B's placeholders, re-run task06 and task07, and the banner stops.
  Only then are the gains real. Nothing from a stubbed run goes in the report.

  Both people should work from the same params_propofol.m. If it has to change, one
  person owns it and the other takes their copy, otherwise the two halves get
  tuned against different numbers and the results will not line up.

FOLDERS

  lib/     the functions worth not reading. Everything else is inline.
           Every one is prefixed pa_ (propofol anaesthesia) so that no file in
           this project can ever be shadowed by a same-named file in another
           folder on the MATLAB path. Check with:  which pa_sim_loop -all
  cases/   downloaded recordings. Never deleted by a rerun.
  out/     what the tasks hand each other. Safe to delete and regenerate.
  figs/    fig_<task>_<n>.png, numbered to match the report sections.

NOTES

  - Data comes from VitalDB (https://vitaldb.net/dataset), CC BY 4.0. Cite it.
  - Mains interference is at 60 Hz in these recordings, not 50. See params_propofol.m.
  - task01 is a gate: check its figure before running anything else.
  - If you change anything in the BSP chain, the delay in task05 moves, so
    tasks 06 onwards have to be run again. Tuning on an old delay gives results
    that look fine and are not.
  - Toolboxes: Signal Processing (buttord, butter, filtfilt, freqz, fft) and
    Control System (tf, ss, ss2tf, eig, feedback, pid, margin, pade, rlocus,
    step, stepinfo, damp, dcgain, bandwidth, isstable). Both are the ones the
    lab manuals already require. The classifier is written out by hand in
    lib/pa_lda_train.m so no Statistics toolbox is needed.

WHICH LAB EACH TASK FOLLOWS

  task01   BSP Lab 09   load a real recording from a public database and plot it
  task02   BSP Lab 07   buttord / butter / freqz filter design
           BSP Lab 11   high-pass -> notch -> band-pass order, the five bands,
                        and judging the result from the frequency spectrum
  task03   BSP Lab 12   feature extraction, named feature labels, each group
                        pulled out as its own variable. Lab 12 names spectral
                        entropy explicitly
  task04   none         no classification lab exists in either manual. The
                        threshold rule, the LDA and the ablation table are mine
  task05   BSP Lab 12   the feature. The calibration, smoothing and the delay
                        measurement are mine
  task06   BMCS Lab 08  state space, A/B/C/D, eig, ss2tf, step. Lab 08's own
                        TASK 05 is a two-compartment drug model; this is the
                        same model with four compartments
  task07   BMCS Lab 13  kp / ki / kd and pid(), the uncompensated step plotted
                        first, legends built with sprintf
           BMCS Lab 11  Bode, corner frequency, bandwidth
           BMCS Lab 12  margin, gain and phase margins, pole, isstable
           BMCS Lab 14  root locus
                        Ziegler-Nichols is NOT in either manual. See the note
                        in task07 section 7.2
  task08   BMCS Lab 13  TASK 08 puts a Saturation block in the loop. The
                        anti-windup and the artefact gate are mine
  task09   BMCS Lab 13  sweep, one figure, legend, then say what the effect was
  task10   none         mine. It computes nothing

CHANGES IN THIS BUILD (22 Dec)
------------------------------
- task10_gui no longer calls params_propofol. A function that holds callbacks
  has a static workspace, so a script cannot create variables inside it. The
  viewer now reads outDir from its own location and uMax / MAPfloor back out
  of s08_loop.mat, which task08 already saves.
- Feature window is decoupled from the controller sample time. params has a
  new featWinSec (20 s) and subWinSec is now 1 s, so each epoch's spectrum is
  averaged over 39 segments instead of 7. The window ENDS at the epoch time,
  so it only ever uses past samples. Set featWinSec = 2 to get the old
  behaviour back.
- tau_bsp in task05 now includes featWinSec/2 as well as the smoothing delay,
  because a window ending at t represents the middle of that window. L is
  therefore larger and tasks 06 and 07 must be re-run after task05.
- All figure titles, axis labels and section headings are lowercase.
- The state-space and transfer function objects in tasks 06 and 07 are no
  longer echoed as display blocks. Coefficients print as text with num2str,
  and stepinfo is printed field by field with fprintf.
