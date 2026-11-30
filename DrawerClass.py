import circHelpers as cH
from PIL import Image, ImageDraw, ImageFont
from collections import namedtuple
from Bio import SeqIO

##define structures
ORF_struct = namedtuple("ORF_struct", "name start length isCompl drawlevel color end drawG5 drawG3")
SEQ_data   = namedtuple("SEQ_data", "name length add5 add3")


class MyGenomeDrawer():
  
    def __init__(self):
        self._initBasicNumbers()
        #Derivative values
        self.thinkness = 0
        self.nextSegY = 0
        self.image = Image.new("RGBA", (500,500), (255,255,255,255))
        self.customFontData = False
        self.CustomData = {}
        self.ColorsDictionary = {"RdRp" : "Green", "polymerase" : "Green"}


    def _cleanContainers(self):
        self.ORF_array    = []
        self.usedSequences = []    
        self.thinkness = 0
        self.nextSegY = 0    

    def _initCustomNumbers(self):
        self.ORF_array    = []
        self.usedSequences = []
        self.ORF_Color_Basic     = self.CustomData["ORF_Color_Basic:"].get()
        self.padding_top         = int(self.CustomData["padding_top:"].get())
        self.padding_side        = int(self.CustomData["padding_side:"].get())
        self.padding_ORF         = int(self.CustomData["padding_ORF:"].get())
        self.padding_ORF_level   = int(self.CustomData["padding_ORF_level:"].get())
        self.padding_text        = int(self.CustomData["padding_text:"].get())
        self.padding_header_x      = int(self.CustomData["padding_header_x:"].get())
        self.padding_header_y       = int(self.CustomData["padding_header_y:"].get())
        self.circle_point_size   = int(self.CustomData["circle_point_size:"].get())
        self.ORF_width           = int(self.CustomData["ORF_width:"].get())
        self.line_width          = int(self.CustomData["line_width:"].get())
        self.isOnlyOne           = False
        self.scale_horizontal    = int(self.CustomData["scale_horizontal:"].get())
        self.leftGenomeText      = ""
        self.rightGenomeText     = ""
        self.num_font_size       = int(self.CustomData["num_font_size:"].get())
        self.head_font_size      = int(self.CustomData["head_font_size:"].get())
        self.title_font_size     = int(self.CustomData["title_font_size:"].get())
        self.orf_font_size       = int(self.CustomData["orf_font_size:"].get())
        self.font_file           = self.CustomData["font_file:"].get()
        self.font_circular_scale = int(self.CustomData["font_circular_scale:"].get())
        self.font_scale          = int(self.CustomData["font_scale:"].get())
        return

    def _initBasicNumbers(self):
        self.ORF_array    = []
        self.usedSequences = []
        self.ORF_Color_Basic     = "Purple"
        self.padding_top         = 25
        self.padding_side        = 42
        self.padding_ORF         = 40
        self.padding_ORF_level   = 50
        self.padding_text        = 15
        self.padding_header_x      = 10
        self.padding_header_y       = 37
        self.circle_point_size   = 6
        self.ORF_width           = 13
        self.line_width          = 5
        self.isOnlyOne           = False
        self.scale_horizontal    = 1
        self.leftGenomeText      = ""
        self.rightGenomeText     = ""
        self.num_font_size       = 13
        self.head_font_size      = 19
        self.orf_font_size       = 16
        self.title_font_size     = 20
        self.font_file           = "OpenSans-Regular.ttf"
        self.font_circular_scale = 2
        self.font_scale          = 1

    def setCustomColorDictionary(self, colordata):
        self.ColorsDictionary = colordata
        return


    def setCustomFontData(self, data):
        self.CustomData = data
        self._initCustomNumbers()
        self.customFontData = True
        return

    def _getColorFromDictionary(self, orfprod, orflabel):
        color = self.ORF_Color_Basic
        if (orfprod in self.ColorsDictionary):
            color = self.ColorsDictionary[orfprod]
        elif(orflabel in self.ColorsDictionary):
            color = self.ColorsDictionary[orflabel]
        return color


    def _defineStrandDirection(self, rcRNA):
        if (rcRNA == True):
            self.leftGenomeText  = "3`"
            self.rightGenomeText = "5`"
        else:
            self.leftGenomeText  = "5`"
            self.rightGenomeText = "3`"

    def _findStopReadThrough(self, sequence, start, end, list, add5, level, orfIsCompl):
        fragment = sequence.seq[int(start):int(end)].translate()
        size = 0
        tStr = fragment[:-1].split("*")
        for i in range(0, len(tStr) - 1):
            size += len(tStr[i]) * 3
            newStop = ORF_struct("STOP_CODON", start + add5 + size , 3, orfIsCompl, level, "", 0, 0, 0)
            list.append(newStop)
        return

    def _genLengthText(self, seqdata):
        s = ""
        if (seqdata.add5 != 0 or seqdata.add3 != 0):
            s += ">"
        s += str(seqdata.length - seqdata.add5 - seqdata.add3)
        return s


    def _genSeqName(self, seq, filetype):
        s = ""
        if (filetype == "gb"):
            s += seq.annotations["organism"]
        elif(filetype == "snapgene"):
            s += seq.description    
        ##
        return s

    def _drawSegText(self, seqdata, batchmode, num, y):
        # in batch mode treat each sequence as a separate virus
        # in that case pull name out of seq data
        if (not batchmode):
            if (not self.isOnlyOne): 
                self.drawObj.text((self.padding_side + self.padding_header_x, y - self.padding_header_y), text=("Segment " + str(num)), fill="Black", font=self.header_font, anchor="la")
        else:
            self.drawObj.text((self.padding_side + self.padding_header_x, y - self.padding_header_y), text=seqdata.name, fill="Black", font=self.header_font, anchor="la")
        return

    def _drawGap(self, orf, currY):
        y_ORF = currY
        x1_ORF = self.padding_side + orf.start * self.scale_horizontal
        x2_ORF = x1_ORF + orf.length * self.scale_horizontal
        # отрисовка наших геномных блоков
        self.drawObj.rectangle([(x1_ORF, y_ORF - self.ORF_width), (x2_ORF, y_ORF + self.ORF_width)], orf.color, outline="Black")
        return
    
    def _drawStop(self, orf, currY, txtFont):
        y_ORF = currY
        x1_ORF = self.padding_side + orf.start * self.scale_horizontal
        x2_ORF = x1_ORF + orf.length * self.scale_horizontal
        # отрисовка наших геномных блоков
        self.drawObj.text((x1_ORF, y_ORF + self.ORF_width),  "*", fill="Black", font=txtFont, anchor="mm")
        return

    def _drawORF(self, orf, currY, txtFont, drawRC):
        x2_ORF = self.padding_side + (orf.start + orf.length) * self.scale_horizontal
        length = orf.length * self.scale_horizontal
        isTooSmall = length > self.ORF_width * 3
        if (not drawRC): self._drawNormalORF(orf, currY, isTooSmall, orf.drawG3, orf.drawG5)
        else: self._drawComplementORF(orf, currY, isTooSmall, orf.drawG3, orf.drawG5)
        return

    def _drawComplementORF(self, orf, currY, drawArrowText, drawG3, drawG5):
        arrowColor = orf.color
        y_ORF = currY + self.padding_ORF + self.padding_ORF_level * orf.drawlevel
        x1_ORF = self.padding_side + orf.start * self.scale_horizontal
        x2_ORF = x1_ORF + orf.length * self.scale_horizontal
        x_caption = int((x2_ORF + x1_ORF) / 2)
        y_caption = y_ORF
        x1_ORF_line = x1_ORF + self.ORF_width * 3
        x1_ORF_rect = x1_ORF + self.ORF_width * 2
        if (drawG5 != 0): arrowColor = "Gray"
        # отрисовка наших геномных блоков
        if (drawArrowText):
            self.drawObj.rectangle([(x1_ORF_rect, y_ORF - self.ORF_width), (x2_ORF, y_ORF + self.ORF_width)], orf.color, outline="Black")
            self.drawObj.regular_polygon(bounding_circle=(x1_ORF_rect, y_ORF, self.ORF_width * 2), n_sides=3, rotation=90, fill=arrowColor, outline="Black" )
            self.drawObj.line([(x1_ORF_line, y_ORF - self.ORF_width), (x1_ORF_line, y_ORF + self.ORF_width)], orf.color, width=1)
            # отрисовка подписей
            self.drawObj.text((x_caption, y_caption),  orf.name, fill="White", font=self.orf_font, anchor="mm")
        else:
            self.drawObj.rectangle([(x1_ORF, y_ORF - self.ORF_width), (x2_ORF, y_ORF + self.ORF_width)], orf.color, outline="Black")

        return

    def _drawNormalORF(self, orf, currY, drawArrowText, drawG3, drawG5):
        arrowColor = orf.color
        y_ORF = currY + self.padding_ORF + self.padding_ORF_level * orf.drawlevel
        x1_ORF = self.padding_side + orf.start * self.scale_horizontal
        x2_ORF = x1_ORF + orf.length * self.scale_horizontal
        x_caption = int((x2_ORF + x1_ORF) / 2)
        y_caption = y_ORF
        x2_ORF_line = x2_ORF - self.ORF_width * 3
        x2_ORF_rect = x2_ORF - self.ORF_width * 2
        if (drawG3 != 0): arrowColor = "Gray"
        if (drawG5 != 0):
            x1_GAP = self.padding_side + 1 * self.scale_horizontal
            x2_GAP = x1_ORF + orf.length * self.scale_horizontal
            x2_GAP_rect = x2_GAP- self.ORF_width * 2
            self.drawObj.rectangle([(x1_GAP, y_ORF - self.ORF_width), (x2_GAP_rect, y_ORF + self.ORF_width)], "Gray", outline="Black")
        # отрисовка наших геномных блоков
        # если регио слишком мелкий, опустить стрелку и подпись
        if(drawArrowText):
            self.drawObj.rectangle([(x1_ORF, y_ORF - self.ORF_width), (x2_ORF_rect, y_ORF + self.ORF_width)], orf.color, outline="Black")
            self.drawObj.regular_polygon(bounding_circle=(x2_ORF_rect, y_ORF, self.ORF_width * 2), n_sides=3, rotation=270, fill=arrowColor, outline="Black")
            self.drawObj.line([(x2_ORF_line, y_ORF - self.ORF_width), (x2_ORF_line, y_ORF + self.ORF_width)], orf.color, width=1)
            # отрисовка подписей
            self.drawObj.text((x_caption, y_caption),  orf.name, fill="White", font=self.orf_font, anchor="mm")
        else:
            self.drawObj.rectangle([(x1_ORF, y_ORF - self.ORF_width), (x2_ORF, y_ORF + self.ORF_width)], orf.color, outline="Black")

        return


    def _drawNormal(self, i, usedSequences):
        # calculate positions
        c = i + 1
        y = self.nextSegY + self.thinkness
        x2 = self.padding_side + usedSequences[i].length * self.scale_horizontal
        #отрисовка общих вещей - геном, размер etc
        self.drawObj.line([(self.padding_side, y), (x2, y)], fill="Black", width=self.line_width)
        self.drawObj.text((self.padding_side - self.padding_text, y - self.padding_text), text=self.leftGenomeText, fill="Black", font=self.number_font, anchor="la")
        self.drawObj.text((int(x2 + self.padding_text / 2), y - self.padding_text), text=self.rightGenomeText, fill="Black", font=self.number_font, anchor="la")
        self.drawObj.text((x2 + 5, y + 5),  text = self._genLengthText(usedSequences[i]), fill="Black", font=self.number_font, anchor="la")
        self._drawSegText(usedSequences[i], self.isBatch, c, y)
        #отрисовка ORF
        for orf in self.ORF_array[i]:
            if (orf.name == "GAP"):
                self._drawGap(orf, y)
            elif (orf.name == "STOP_CODON"):
               self._drawStop(orf, y, self.number_font)
            else:
                if (orf.isCompl == 1): self._drawORF(orf, y, self.number_font, False)
                else: self._drawORF(orf, y, self.number_font, True)
            self.nextSegY = self.nextSegY + self.padding_ORF_level * orf.drawlevel
        self.nextSegY = self.nextSegY + self.thinkness
        return


    def _drawCircular(self, i, usedSequences, xsize, xname):
        # отрисовка циркулярных вирусов
        padding_all = self.padding_side * 3
        y_circle_padding = (xsize * i) + padding_all + xsize / 4
        x2 = padding_all + usedSequences[i].length * self.scale_horizontal
        center_x    = self.padding_side + (x2) / 2
        # мы предполагаем что ySize >= xSize
        seg_y_end   = y_circle_padding + x2
        seg_y_start = y_circle_padding
        circle_xy   = (padding_all, seg_y_start + padding_all, x2, seg_y_end)
        center_y    = seg_y_start + padding_all + (seg_y_end - seg_y_start - padding_all) / 2
        circle_xy_a = []
        circle_xy_a.append((padding_all +self. padding_ORF, seg_y_start + padding_all + self.padding_ORF,  x2 - self.padding_ORF, seg_y_end - self.padding_ORF))
        circle_xy_a.append((padding_all + 2 * self.padding_ORF, seg_y_start + padding_all + 2 * self.padding_ORF, x2 - 2 * self.padding_ORF, seg_y_end - 2 * self.padding_ORF))
        circle_xy_a.append((padding_all + 3 * self.padding_ORF, seg_y_start + padding_all + 3 * self.padding_ORF, x2 - 3 * self.padding_ORF, seg_y_end - 3 * self.padding_ORF))
        circle_xy_a.append((padding_all - self.padding_ORF / 3, seg_y_start + padding_all - self.padding_ORF / 3,  x2 + self.padding_ORF / 3, seg_y_end + self.padding_ORF / 3))

        self.drawObj.text((self.padding_side, self.padding_top), text=xname, fill="Black", font=self.title_font, anchor="la")
        self.drawObj.ellipse(circle_xy, 'white', outline='Black', width=self.line_width)
        # для циркулярных длина в центре круга
        self.drawObj.text((center_x, center_y),  text = self._genLengthText(usedSequences[i]), fill="Black", font=self.number_font, anchor="la")
        self._drawSegText(usedSequences[i], self.isBatch, i + 1, 3 * self.padding_header_y + seg_y_start)
        #отрисовка ORF
        for orf in self.ORF_array[i]:
            circ_level = orf.drawlevel
            if (orf.name == "GAP"): circ_level = 3
            d_start = (orf.start * 360) / usedSequences[i].length
            d_end   = ((orf.start + orf.length) * 360) / usedSequences[i].length

            # отрисовка наших геномных блоков
            adj = cH._getArrowArcAdj(circle_xy_a[circ_level], self.ORF_width)
            if (orf.isCompl != 1):
                new  = cH._getArrowStart(circle_xy_a[circ_level], d_start, adj, True, self.ORF_width)
                if ((orf.name != "GAP")): self.drawObj.regular_polygon(bounding_circle=new, n_sides=3, rotation=(-adj - d_start), fill=orf.color, outline="Black")
                adj_start = d_start + adj
                adj_end = d_end
            else:
                new  = cH._getArrowStart(circle_xy_a[circ_level], d_end, adj, False, self.ORF_width)
                if ((orf.name != "GAP")): self.drawObj.regular_polygon(bounding_circle=new, n_sides=3, rotation=(180 - d_end + adj), fill=orf.color, outline="Black")
                adj_start = d_start
                adj_end = d_end - adj
            
            self.drawObj.arc(circle_xy_a[circ_level], adj_start, adj_end, orf.color, width=(self.ORF_width * 2))
            # отрисовка подписей
            if (orf.name != "GAP"):
                txtpoint  = cH._getEndXY(circle_xy_a[circ_level], (d_start + d_end) / 2, self.circle_point_size, self.ORF_width)
                self.drawObj.ellipse(txtpoint, 'black', outline='Black', width=self.line_width)
                lineCoordinate = cH._getTextlineCoord(txtpoint, seg_y_end, seg_y_start, (d_start + d_end) / 2, self.padding_text)
                self.drawObj.line(lineCoordinate, fill="Black", width=int(self.line_width / 2))
                self.drawObj.text(lineCoordinate[1],  orf.name, fill="Black", font=self.orf_font, anchor="la")

        return





    def DrawGenomeImage(self, workload, xSize=700, xName="Virus name", xOutput="default.png", rcRNA=False, dpiUsed=300, isBatch=False, scale=1, circular=False, drawstops=False, fileformat="gb", height="-"):
        
        #print(self.line_width)
        #if outputfile dont specified and name is specified, set output name the same as name
        if ((xOutput == "default") and (xName != "Virus name")):
            xOutput = xName
        self._defineStrandDirection(rcRNA)
        
        self.image.save("debug.png", "PNG", dpi=(dpiUsed,dpiUsed))
        # use bigger fonts for circular images
        
        if (circular): self.font_scale = self.font_circular_scale    
        
        self.padding_top         = int( scale * self.padding_top)
        self.padding_side        = int( scale * self.padding_side)
        self.padding_ORF         = int( scale * self.padding_ORF)
        self.padding_ORF_level   = int( scale * self.padding_ORF_level)
        self.padding_text        = int( scale * self.padding_text)
        self.padding_header_x      = int( scale * self.padding_header_x)
        self.padding_header_y       = int( scale * self.padding_header_y)
        self.ORF_width           = int( scale * self.ORF_width)
        self.line_width          = int( scale * self.line_width)
        self.num_font_size       = int( scale * self.num_font_size * self.font_scale)
        self.orf_font_size       = int(scale * self.orf_font_size * self.font_scale)
        self.head_font_size      = int( scale * self.head_font_size * self.font_scale)
        self.title_font_size     = int( scale * self.title_font_size * self.font_scale)
        self.circle_point_size   = int( scale * self.circle_point_size)        

        self.isBatch = isBatch
        #####
        # Work with seq
        seqCount = 0
        for file in workload:
            for sequence in SeqIO.parse(file, fileformat):
                add5 = 0
                add3 = 0
                seqCount = seqCount + 1
                sLen = len(sequence.seq)
                sName = self._genSeqName(sequence, fileformat)
                allORFs  = []
                lastend = 0
                orfLevel    = 0
                for j in range(0, len(sequence.features)):
                    featureType = sequence.features[j].type 
                    if(featureType == "CDS" or featureType == "gap" or featureType == "misc_feature"):
                        orfName     = ""
                        orfColor    = self.ORF_Color_Basic
                        orfStart    = int(sequence.features[j].location.start)
                        orfEnd      = int(sequence.features[j].location.end)
                        # Note -1 is complement, 1 is normal
                        orfIsCompl = sequence.features[j].location.strand
                        if (lastend > orfStart):
                            orfLevel += 1
                        else: orfLevel = 0
                        lastend  = orfEnd

                        if (featureType == "CDS" or featureType == "misc_feature"):
                            if (not circular and drawstops): self._findStopReadThrough(sequence, orfStart, orfEnd, allORFs, add5, orfLevel, orfIsCompl)

                        try:
                            orfLabel = sequence.features[j].qualifiers["label"][0]
                        except:
                            orfLabel = ""
                        try:
                            orfProd  = sequence.features[j].qualifiers["product"][0]
                        except:
                            orfProd = ""

                        if (orfLabel != ""):
                            orfName = orfLabel
                        elif(orfProd != ""):
                            orfName = orfProd
                        else:
                            orfName = "Unknown"

                        orfColor = self._getColorFromDictionary(orfProd, orfLabel)                        

                        if(featureType == "misc_feature"):
                            orfColor = "Blue"

                        ################################################################
                        #   Treatment of the gaps
                        #
                        if (featureType == "gap"):
                            orfName  = "GAP"
                            orfColor = "Gray"
                            if (orfStart <= 1 and orfEnd == 1):
                                add5 = int(sequence.features[j].qualifiers["estimated_length"][0])
                                sLen += add5
                                orfStart = -add5
                                orfEnd = 0
                                #####################
                                # 5-end
                                # Loop all existing features. If ORFs starts 3 nt to the end, extend them by add5 as well
                                #
                                for i in range(0, len(allORFs)):
                                    orf = allORFs[i]
                                    allORFs[i] = allORFs[i]._replace(start = (add5 + orf.start))
                                    if (orf.start <= 3):
                                        #gappedORF = ORF_struct("", orf.end, add3 + 1, 0, orf.drawlevel, "Gray", -1, 0, 0)
                                        allORFs[i] = allORFs[i]._replace(start = (add5))
                                        allORFs[i] = allORFs[i]._replace(drawG5 = add5)

                            elif (orfStart == (sLen - add5 - 1) and orfEnd == (sLen - add5)):
                                add3 = int(sequence.features[j].qualifiers["estimated_length"][0])
                                #####################
                                # 3-end
                                # Loop all existing features. If ORFs finish 3 nt to the end, extend them by add3 as well
                                #
                                for i in range(0, len(allORFs)):
                                    orf = allORFs[i]
                                    if (orf.end >= sLen - add5 - 2):
                                        #gappedORF = ORF_struct("", orf.end, add3 + 1, 0, orf.drawlevel, "Gray", -1, 0, 0)
                                        allORFs[i] = allORFs[i]._replace(length = (sLen + add3 + 1 - orf.start))
                                        allORFs[i] = allORFs[i]._replace(drawG3 = add3)
                                orfStart += 1
                                sLen += add3
                                orfEnd = sLen - add5 + 1
                                #allORFs.insert(0, gappedORF)


                        newOrf = ORF_struct(orfName, orfStart + add5 , (orfEnd + add5) - (orfStart + add5), orfIsCompl, orfLevel, orfColor, (orfEnd + add5), 0, 0)
                        allORFs.append(newOrf)
                newData = SEQ_data(sName, sLen, add5, add3)
                self.usedSequences.append(newData)
                self.ORF_array.append(allORFs)

       
        if (seqCount == 1):
            self.isOnlyOne = True        
        
        #calculate some important stuff
        self.thinkness   = self.padding_ORF / 2 + self.ORF_width + self.padding_ORF + self.padding_header_y
        #y-size с запасом, чтобы всё точно влезло
        ySize       = int (self.padding_top + self.thinkness * (seqCount + 1)) * 3
        if (circular): ySize = int (self.padding_top * 3 + xSize + xSize * (seqCount))        

        # найти масштаб, используя максимальную длину сгмента и xSize
        # сперва найти самый длинный сегмент
        max_length = 0
        for i in range(0, len(self.usedSequences)):
            if (self.usedSequences[i].length > max_length):
                max_length = self.usedSequences[i].length


        # далее отмасштабировать, предполагая что мы хотим оставить по
        # крайней мере padding справа и слева
        if (not circular):
            self.scale_horizontal = (xSize - self.padding_side * 2 ) / (max_length)
        else:
            self.scale_horizontal = (xSize - self.padding_side * 6) / (max_length)

        #Override ySize if it is specified
        if (height != "-" and height != "" and height != "0" and height != " "):
            ySize = int(height)

        self.image = Image.new("RGBA", (xSize,ySize), (255,255,255,255))

        # чтоб рисовать надо создать отдельный объект ImageDraw
        self.drawObj = ImageDraw.Draw(self.image)
        # создать шрифт для прорисовки
        self.number_font    = ImageFont.truetype(self.font_file, self.num_font_size)
        self.header_font    = ImageFont.truetype(self.font_file, self.head_font_size)
        self.title_font    = ImageFont.truetype(self.font_file, self.title_font_size)
        self.orf_font      = ImageFont.truetype(self.font_file, self.orf_font_size)

        nextSegY = self.padding_top
        maxLevel = 0

        # Name on the top of it
        self.drawObj.text((self.padding_side, self.padding_top), text=xName, fill="Black", font=self.title_font, anchor="la")
        
        
        for i in range(0, len(self.usedSequences)):
            if (not circular):
                self._drawNormal(i, self.usedSequences)
            else:
                self._drawCircular(i, self.usedSequences, xSize, xName)        
        
        # в конце не забыть
        
        self.image.save(xOutput, "PNG", dpi=(dpiUsed,dpiUsed))
        self._cleanContainers()
        if (not self.customFontData):
            self._initBasicNumbers()
        else:
            self._initCustomNumbers()
     
        return




