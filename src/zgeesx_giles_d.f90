!  ZGEESX_D: Forward-mode differentiated ZGEESX (expert complex Schur)
!
!  =====================================================================
SUBROUTINE ZGEESX_D(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                    w, wd, vs, vsd, ldvs, rconde, rcondv, &
                    work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8

  INTEGER :: i, j, lwmin
  DOUBLE PRECISION :: diff_mag
  COMPLEX*16, ALLOCATABLE :: dT(:,:), temp(:,:)

  LOGICAL :: LSAME
  EXTERNAL :: ZGEESX, LSAME, ZGEMM

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -19
    RETURN
  END IF

  CALL ZGEESX(jobvs, sort, select, sense, N, A, LDA, SDIM, W, VS, LDVS, &
              RCONDE, RCONDV, WORK, LWORK, RWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dT(N, N), temp(N, N))

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vsd(j, i) = CZERO
    END DO
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        DEALLOCATE(dT, temp)
        RETURN
      END IF
    END DO
  END DO

  CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VS, LDVS, CZERO, temp, N)
  CALL ZGEMM('C', 'N', N, N, N, CONE, VS, LDVS, temp, N, CZERO, dT, N)

  DO i = 1, N
    WD(i) = dT(i, i)
  END DO

  DEALLOCATE(dT, temp)

END SUBROUTINE ZGEESX_D








