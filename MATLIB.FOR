C     ============================================================
C     MATLIB - MATHEMATICAL SUBROUTINE LIBRARY
C     WRITTEN FOR IBM SYSTEM/360 MODEL 40
C     DEPARTMENT OF APPLIED MATHEMATICS
C     MASSACHUSETTS INSTITUTE OF TECHNOLOGY
C     DECEMBER 1969
C     ============================================================
C
C     THIS PROGRAM COMPUTES THE EIGENVALUES OF A SYMMETRIC
C     MATRIX USING THE JACOBI ROTATION METHOD AND PERFORMS
C     NUMERICAL INTEGRATION VIA SIMPSON'S RULE.
C
C     AUTHOR: A. SAFAROV
C     PUNCH CARD DECK NO. 4017
C     ============================================================
C
      PROGRAM MATLIB
      IMPLICIT NONE
      INTEGER I, J, N, MAXITR, ITERCT
      REAL A(10,10), EIGVAL(10), SUM, PI, H
      REAL X, FX, INTGRL, ERROR, EXACT
      REAL TOL
C
C     --- SECTION 1: EIGENVALUE COMPUTATION ---
C
      WRITE(6,100)
  100 FORMAT(1X,'============================================')
      WRITE(6,101)
  101 FORMAT(1X,'  MATLIB V1.0 - MATHEMATICAL LIBRARY')
      WRITE(6,102)
  102 FORMAT(1X,'  IBM SYSTEM/360 - MIT DEPT. OF MATH')
      WRITE(6,103)
  103 FORMAT(1X,'  DECEMBER 1969')
      WRITE(6,100)
      WRITE(6,104)
  104 FORMAT(/)
C
C     INITIALIZE A 3X3 SYMMETRIC TEST MATRIX
C
      N = 3
      A(1,1) = 4.0
      A(1,2) = 1.0
      A(1,3) = 0.0
      A(2,1) = 1.0
      A(2,2) = 3.0
      A(2,3) = 1.0
      A(3,1) = 0.0
      A(3,2) = 1.0
      A(3,3) = 2.0
C
      WRITE(6,200)
  200 FORMAT(1X,'INPUT MATRIX:')
      DO 10 I = 1, N
         WRITE(6,201) (A(I,J), J=1,N)
  201    FORMAT(1X, 3F10.4)
   10 CONTINUE
      WRITE(6,104)
C
C     COMPUTE DIAGONAL SUM (TRACE) AS CHECK
C
      SUM = 0.0
      DO 20 I = 1, N
         SUM = SUM + A(I,I)
   20 CONTINUE
      WRITE(6,202) SUM
  202 FORMAT(1X,'TRACE OF MATRIX = ', F10.4)
C
C     COMPUTE EIGENVALUES BY JACOBI METHOD
C     (SIMPLIFIED FOR 3X3 CASE)
C
      MAXITR = 100
      TOL = 1.0E-06
      CALL JACOBI(A, N, EIGVAL, MAXITR, TOL, ITERCT)
C
      WRITE(6,203) ITERCT
  203 FORMAT(1X,'JACOBI CONVERGED IN ', I4, ' ITERATIONS')
      WRITE(6,204)
  204 FORMAT(1X,'EIGENVALUES:')
      DO 30 I = 1, N
         WRITE(6,205) I, EIGVAL(I)
  205    FORMAT(1X,'  LAMBDA(', I1, ') = ', F12.6)
   30 CONTINUE
C
C     VERIFY: SUM OF EIGENVALUES SHOULD EQUAL TRACE
C
      SUM = 0.0
      DO 40 I = 1, N
         SUM = SUM + EIGVAL(I)
   40 CONTINUE
      WRITE(6,206) SUM
  206 FORMAT(1X,'SUM OF EIGENVALUES = ', F10.4)
      WRITE(6,104)
C
C     --- SECTION 2: NUMERICAL INTEGRATION ---
C     COMPUTE INTEGRAL OF SIN(X) FROM 0 TO PI
C     EXACT ANSWER = 2.0
C
      WRITE(6,300)
  300 FORMAT(1X,'NUMERICAL INTEGRATION TEST')
      WRITE(6,301)
  301 FORMAT(1X,'INTEGRAL OF SIN(X) FROM 0 TO PI')
      WRITE(6,104)
C
      PI = 3.14159265
      EXACT = 2.0
C
      DO 50 N = 10, 100, 10
         CALL SIMPSN(0.0, PI, N, INTGRL)
         ERROR = ABS(INTGRL - EXACT)
         WRITE(6,302) N, INTGRL, ERROR
  302    FORMAT(1X,'N=',I4,' INTEGRAL=',F12.8,
     &         ' ERROR=',E12.4)
   50 CONTINUE
C
      WRITE(6,104)
      WRITE(6,400)
  400 FORMAT(1X,'*** COMPUTATION COMPLETE ***')
      WRITE(6,401)
  401 FORMAT(1X,'*** END OF JOB ***')
C
      STOP
      END
C
C     ============================================================
C     SUBROUTINE JACOBI
C     COMPUTES EIGENVALUES OF SYMMETRIC MATRIX BY
C     JACOBI ROTATION METHOD
C     ============================================================
C
      SUBROUTINE JACOBI(A, N, EIGVAL, MAXITR, TOL, ITERCT)
      IMPLICIT NONE
      INTEGER N, MAXITR, ITERCT
      REAL A(10,10), EIGVAL(10), TOL
      INTEGER I, J, P, Q, K
      REAL OFFSUM, THETA, C, S, T
      REAL APP, AQQ, APQ, AIP, AIQ
C
      ITERCT = 0
C
   60 CONTINUE
      ITERCT = ITERCT + 1
C
C     FIND LARGEST OFF-DIAGONAL ELEMENT
C
      OFFSUM = 0.0
      P = 1
      Q = 2
      DO 70 I = 1, N
         DO 80 J = I+1, N
            IF (ABS(A(I,J)) .GT. OFFSUM) THEN
               OFFSUM = ABS(A(I,J))
               P = I
               Q = J
            END IF
   80    CONTINUE
   70 CONTINUE
C
C     CHECK CONVERGENCE
C
      IF (OFFSUM .LT. TOL) GO TO 90
      IF (ITERCT .GE. MAXITR) GO TO 90
C
C     COMPUTE ROTATION ANGLE
C
      IF (ABS(A(P,P) - A(Q,Q)) .LT. 1.0E-10) THEN
         THETA = 3.14159265 / 4.0
      ELSE
         THETA = 0.5 * ATAN(2.0*A(P,Q)/(A(P,P)-A(Q,Q)))
      END IF
C
      C = COS(THETA)
      S = SIN(THETA)
C
C     APPLY ROTATION
C
      DO 85 I = 1, N
         IF (I .NE. P .AND. I .NE. Q) THEN
            AIP = A(I,P)
            AIQ = A(I,Q)
            A(I,P) = C*AIP + S*AIQ
            A(P,I) = A(I,P)
            A(I,Q) = -S*AIP + C*AIQ
            A(Q,I) = A(I,Q)
         END IF
   85 CONTINUE
C
      APP = A(P,P)
      AQQ = A(Q,Q)
      APQ = A(P,Q)
      A(P,P) = C*C*APP + 2.0*S*C*APQ + S*S*AQQ
      A(Q,Q) = S*S*APP - 2.0*S*C*APQ + C*C*AQQ
      A(P,Q) = 0.0
      A(Q,P) = 0.0
C
      GO TO 60
C
   90 CONTINUE
C
C     EXTRACT EIGENVALUES FROM DIAGONAL
C
      DO 95 I = 1, N
         EIGVAL(I) = A(I,I)
   95 CONTINUE
C
      RETURN
      END
C
C     ============================================================
C     SUBROUTINE SIMPSN
C     NUMERICAL INTEGRATION BY SIMPSON'S RULE
C     INTEGRATES SIN(X) FROM A TO B WITH N INTERVALS
C     ============================================================
C
      SUBROUTINE SIMPSN(A, B, N, RESULT)
      IMPLICIT NONE
      REAL A, B, RESULT, H, X
      INTEGER N, I
C
      H = (B - A) / REAL(N)
      RESULT = SIN(A) + SIN(B)
C
      DO 110 I = 1, N-1, 2
         X = A + REAL(I) * H
         RESULT = RESULT + 4.0 * SIN(X)
  110 CONTINUE
C
      DO 120 I = 2, N-2, 2
         X = A + REAL(I) * H
         RESULT = RESULT + 2.0 * SIN(X)
  120 CONTINUE
C
      RESULT = RESULT * H / 3.0
C
      RETURN
      END
