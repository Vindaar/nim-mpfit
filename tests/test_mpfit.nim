import std/[math, sequtils, unittest]

import mpfit

proc linearModel(parameters: seq[float], x: float): float =
  parameters[0] + parameters[1] * x

suite "cMPFIT 1.5 compatibility":
  test "fits exact linear data":
    let
      x = @[-2.0, -1.0, 0.0, 1.0, 2.0]
      y = x.mapIt(1.0 + 2.0 * it)
      errors = x.mapIt(0.1)
      initial = @[8.0, -3.0]

    let (parameters, result) = fit(
      linearModel,
      initial,
      x,
      y,
      errors,
      bounds = @[(-10.0, 10.0), (-10.0, 10.0)]
    )

    check result.status > 0
    check result.version == "1.5"
    check abs(parameters[0] - 1.0) < 1e-10
    check abs(parameters[1] - 2.0) < 1e-10
    check result.bestnorm < 1e-20
    check result.xerror.len == 2
    check result.xerror.allIt(it.classify notin {fcNan, fcInf, fcNegInf})

    let copiedErrors = result.error
    check copiedErrors == result.xerror
