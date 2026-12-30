from html.parser import HTMLParser
from collections import Counter
from pathlib import Path
class Report(HTMLParser):
 def __init__(self):
    super().__init__();self.keys=set();self.links=[];self.stats=Counter()
 def handle_starttag(self,t,attrs):
    self.stats[t]+=1
    a=dict(attrs)
    if "id" in a:
        assert a["id"] not in self.keys
        self.keys.add(a["id"])
    if t=='a' and a['href'].startswith('#'):self.links.append(a['href'][1:])
    assert not a.get('src')
x=Report();x.feed(Path('Join_906.html').read_text());x.close()
assert len(x.links)==8 and set(x.links)<=x.keys and x.stats['table']==10 and x.stats['option']==9
print('OK',x.stats['table'],'tables',len(x.links),'section links')
