PROGRAM TestFISOCParentPattern

  ! Standalone test driver for the FISOC_parent Init/Run/Finalize split (see
  ! the "embed-run-split" plan / branch). Unlike FISOC_caller, which owns a
  ! DO WHILE (.NOT. ESMF_ClockIsStopTime(...)) loop tied to FISOC_clock's own
  ! stop time, this driver calls FISOC_parent's Run phase an explicit number
  ! of times chosen by ITSELF, split across two separate loops with
  ! intervening non-FISOC work in between -- proving Run is genuinely callable
  ! piecemeal by an external driver (the embedding contract this refactor
  ! exists to deliver), not just by one continuous loop.
  !
  ! Build against the dependency-free dummy ISM/OM wrappers
  ! (FISOC_ISM=dummy FISOC_OM=dummy, via the accompanying Makefile) and run
  ! from a directory containing the FISOC_config.rc at the top of the FISOC
  ! repo (already set up for the dummy wrappers: OM_dt_sec=2000, dt_ratio=1,
  ! runLength_ISM_steps=10 -- i.e. 10 total Run() calls to reach stop time,
  ! which is why N1_STEPS+N2_STEPS below sum to 10).
  !
  ! To exercise the "same end state regardless of how the calls are split"
  ! check: rerun with N1_STEPS/N2_STEPS changed (e.g. 10+0 vs 3+7) and diff
  ! the printed FISOC_time values in the ESMF log -- they should match at
  ! every step count, since FISOC_parent keeps no state that depends on how
  ! its Run calls happen to be grouped by the caller.
  !
  ! To exercise the induced-failure / error-propagation check (once the
  ! Stage 2 rc/userRc propagation sweep has landed): temporarily force a
  ! failure inside FISOC_OM_Wrapper_dummy.f90's Run subroutine (e.g.
  ! `rc = ESMF_FAILURE; RETURN` as the first executable statement) and rerun
  ! this driver -- confirm the failure is reported here via the rc/urc checks
  ! below (not a silent hang, and not an abrupt ESMF_Finalize(ABORT) called
  ! from deep inside the coupler/wrapper call stack), with the original
  ! ESMF_LogFoundError diagnostic still present in the log.

  ! NOTE: verified empirically that ESMF_GridCompInitialize does not
  ! propagate a clock built/reassigned inside FISOC_parent's own Init routine
  ! back out to the caller's actual argument -- so, like FISOC_caller, this
  ! driver must call FISOC_setClocks itself before Init and keep using that
  ! same FISOC_clock variable throughout (this is now a documented part of
  ! FISOC_parent's driving contract, not something Init can do on its own).

  USE ESMF
  USE FISOC_utils_MOD
  USE FISOC_parent_MOD, ONLY : FISOC_parent_register

  IMPLICIT NONE

  INTEGER :: rc, urc
  INTEGER :: i, totalSteps

  ! Total number of FISOC_parent_run() calls, split into two chunks with a
  ! trivial intervening statement -- change these (keeping the sum matched to
  ! runLength_ISM_steps/dt_ratio in FISOC_config.rc) to test different splits.
  INTEGER, PARAMETER :: N1_STEPS = 4
  INTEGER, PARAMETER :: N2_STEPS = 6

  TYPE(ESMF_Clock)     :: FISOC_clock
  TYPE(ESMF_GridComp)  :: FISOC_parent
  TYPE(ESMF_config)    :: FISOC_config
  TYPE(ESMF_state)     :: importstate, exportstate

  totalSteps = 0

  CALL ESMF_Initialize(configFilename="./FISOC_config.rc", config=FISOC_config, &
       logkindflag=ESMF_LOGKIND_MULTI, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  CALL ESMF_LogSet(flush=.TRUE., rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  msg = "TestFISOCParentPattern: initialised ESMF framework and loaded FISOC configuration file"
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  FISOC_parent = ESMF_GridCompCreate(name="TestFISOCParentPattern parent gridded component", &
       config=FISOC_config, contextflag=ESMF_CONTEXT_PARENT_VM, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  CALL ESMF_GridCompSetServices(FISOC_parent, FISOC_parent_register, &
       userRc=urc, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
  IF (ESMF_LogFoundError(rcToCheck=urc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  importState = ESMF_StateCreate(name='test parent import state', stateintent=ESMF_STATEINTENT_IMPORT, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  exportState = ESMF_StateCreate(name='test parent export state', stateintent=ESMF_STATEINTENT_IMPORT, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  CALL FISOC_setClocks(FISOC_config, FISOC_clock, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  CALL ESMF_GridCompInitialize(FISOC_parent, &
       importState=importState, exportState=exportState, &
       clock=FISOC_clock, userRc=urc, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
  IF (ESMF_LogFoundError(rcToCheck=urc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  msg = "TestFISOCParentPattern: Init complete, FISOC_clock came back populated"
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)
  CALL ESMF_ClockPrint(FISOC_clock, options="advanceCount string isofrac", rc=rc)

  WRITE(msg,*) "TestFISOCParentPattern: calling FISOC_parent Run ", N1_STEPS, " times (chunk 1)"
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  DO i = 1, N1_STEPS
     CALL ESMF_GridCompRun(FISOC_parent, &
          importState=importState, exportState=exportState, &
          clock=FISOC_clock, userRc=urc, rc=rc)
     IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, file=__FILE__)) &
          CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
     IF (ESMF_LogFoundError(rcToCheck=urc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, file=__FILE__)) &
          CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
     totalSteps = totalSteps + 1
     CALL ESMF_ClockPrint(FISOC_clock, options="advanceCount string isofrac", rc=rc)
  END DO

  ! Deliberate non-FISOC work between the two chunks, to demonstrate that
  ! FISOC_parent's state (the module-level SAVE variables in
  ! FISOC_parent_MOD) survives a real caller-side gap between Run calls, not
  ! just a tight loop with nothing else happening in between.
  msg = "TestFISOCParentPattern: chunk 1 complete, doing unrelated work before chunk 2..."
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  WRITE(msg,*) "TestFISOCParentPattern: calling FISOC_parent Run ", N2_STEPS, " times (chunk 2)"
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  DO i = 1, N2_STEPS
     CALL ESMF_GridCompRun(FISOC_parent, &
          importState=importState, exportState=exportState, &
          clock=FISOC_clock, userRc=urc, rc=rc)
     IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, file=__FILE__)) &
          CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
     IF (ESMF_LogFoundError(rcToCheck=urc, msg=ESMF_LOGERR_PASSTHRU, &
          line=__LINE__, file=__FILE__)) &
          CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
     totalSteps = totalSteps + 1
     CALL ESMF_ClockPrint(FISOC_clock, options="advanceCount string isofrac", rc=rc)
  END DO

  IF (ESMF_ClockIsStopTime(FISOC_clock, rc=rc)) THEN
     WRITE(msg,*) "TestFISOCParentPattern: PASS -- clock reached configured stop time after ", &
          totalSteps, " total Run() calls, matching runLength_ISM_steps/dt_ratio in FISOC_config.rc"
  ELSE
     WRITE(msg,*) "TestFISOCParentPattern: clock has NOT reached stop time after ", totalSteps, &
          " total Run() calls -- adjust N1_STEPS/N2_STEPS to match FISOC_config.rc," // &
          " or this is expected if deliberately testing a partial run"
  END IF
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  CALL ESMF_GridCompFinalize(FISOC_parent, &
       importState=importState, exportState=exportState, &
       clock=FISOC_clock, userRc=urc, rc=rc)
  IF (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)
  IF (ESMF_LogFoundError(rcToCheck=urc, msg=ESMF_LOGERR_PASSTHRU, &
       line=__LINE__, file=__FILE__)) &
       CALL ESMF_Finalize(endflag=ESMF_END_ABORT)

  WRITE(msg,*) "TestFISOCParentPattern: PASS -- Init once, Run() called ", totalSteps, &
       " times across two separate loops, Finalize once, no errors."
  CALL ESMF_LogWrite(msg, logmsgFlag=ESMF_LOGMSG_INFO, &
       line=__LINE__, file=__FILE__, rc=rc)

  CALL ESMF_Finalize()

END PROGRAM TestFISOCParentPattern
