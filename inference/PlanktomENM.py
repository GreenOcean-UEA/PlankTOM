from abc import ABC, abstractmethod
import argparse

class PlanktomENM:
  fields = []

  def __init__(self, my_model):
    # tunnel config setup
    # ocean_info
    self.my_model = my_model
    pass

  def request_field(self, field):
    self.fields.append(self.field)

  def preproduction(self):
    for field in self.fields:
      pass

  def production(self):
    # start up before this
    eophis.starter(self.model_core)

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


#####
"""
import PlanktomENM

enm = PlanktomENM(my_model)
enm.request_field("EXP", freq="monthly", aggregate="mean")
enm.request_field("salinity", freq="daily")
enm.init()

def my_model(inputs):
  return {}

  
"""
  


