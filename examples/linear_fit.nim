import std/sequtils

import mpfit

proc linearModel(parameters: seq[float], x: float): float =
  parameters[0] + parameters[1] * x

let
  x = @[-2.0, -1.0, 0.0, 1.0, 2.0]
  y = x.mapIt(1.0 + 2.0 * it)
  uncertainty = x.mapIt(0.1)

let (parameters, result) = fit(
  linearModel,
  @[8.0, -3.0],
  x,
  y,
  uncertainty,
  bounds = @[(-10.0, 10.0), (-10.0, 10.0)]
)

if result.status <= 0:
  raise newException(ValueError, "cMPFIT failed with status " & $result.status)

echo "intercept = ", parameters[0]
echo "slope = ", parameters[1]
echo "cMPFIT version = ", result.version
