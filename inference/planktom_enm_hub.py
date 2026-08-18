from abc import ABC, abstractmethod
import argparse
from typing import Dict

class ENM(ABC):
  @abstractmethod
  def init():
    """Initialise your ENM"""
    pass

  @abstractmethod
  def update(inputs):
    """Inference step of your ENM, with inputs provided in the shape
    specified by input_vars"""
    pass

  @abstractmethod
  def finalise():
    """Tear-down step for your ENM"""
    pass

  @abstractmethod
  def input_vars() -> Dict[str, str]:
    """Which PlankTOM variables are needed?"""
    pass

class Planktom_ENM_Hub():
  enm_models = []

  def __init__(self):
    pass

  def register(self, enm):
    self.enm_models.append(enm)

  def preproduction(self):
    # TODO
    pass

  def production(self):
    # start up before this
    pass

  def go(self):
    if __name__=='__main__':

      parser = argparse.ArgumentParser()
      parser.add_argument('--exec', dest='exec', type=str, default='prod', help='Execution type: preprod or prod')
      args = parser.parse_args()

      eophis.set_mode(args.exec)

      if args.exec == 'preprod':
          self.preproduction()
      elif args.exec == 'prod':
          self.production()
      else:
          eophis.abort(f'Unknown execution mode {args.exec}, use "preprod" or "prod"')
